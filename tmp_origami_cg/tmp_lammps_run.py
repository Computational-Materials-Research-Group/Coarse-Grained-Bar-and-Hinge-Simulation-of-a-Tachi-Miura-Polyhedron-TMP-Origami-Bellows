#!/usr/bin/env python3
"""
tmp_lammps_run.py - complete bar-and-hinge simulation of a Tachi-Miura polyhedron (TMP) column in LAMMPS.

What it does
  1. builds the TMP geometry (front + rear sheet, bonded by flat plates whose diagonals are their outer creases)
  2. converts it to a bar-and-hinge model (atoms = vertices, bonds = bars, dihedrals = fold / panel hinges)
  3. writes tmp.data and in.tmp_compress
  4. runs quasi-static axial compression in LAMMPS (python module), logging H, W, B, energy, force
  5. compares the result with rigid-origami theory: W, B from the published formulas and the hinge energy
     evaluated along the exact folding path -> tmp_compression.csv

Geometry: Yasuda & Yang, PRL 114, 185502 (2015); Yasuda et al., Proc R Soc A 469, 20130351 (2013).
Defaults reproduce the paper bellows of Yasuda et al. 2013: alpha = 45 deg, l = m = d = 30 mm,
initial half main-fold angle 44.4 deg (row tilt thM = 45.6 deg), compressed to 76.2 deg (thM = 13.8 deg).

Units: LAMMPS 'lj' units used as a consistent set: length in mm; hinge stiffness k_fold in energy/(rad^2 mm);
force = energy/mm. Set K_FOLD to your crease stiffness per unit length to get physical forces.

Bonding: the two sheets are joined by flat bonding plates (the glued overlap area), one per row and side, whose
diagonals are the two sheets' outer creases (they cross at Q). This closes the bellows at every crease level.

Run:  python tmp_lammps_run.py          (needs the LAMMPS python module with MOLECULE + EXTRA-MOLECULE)
or :  python tmp_lammps_run.py --write-only ; lmp -in in.tmp_compress
"""
import sys, numpy as np

# ---------------- parameters ----------------
L_, M_, D_, ALPHA = 30.0, 30.0, 30.0, 45.0     # mm, mm, mm, deg
THM0 = 90.0 - 44.4                              # initial row tilt (deg); = 90 - half main-fold angle
THM_END = 90.0 - 76.2                           # final row tilt (deg)
NROWS = 6                                       # rows of panels (2 rows = 1 TMP unit cell) -> 3 cells
K_BAR, K_FOLD, K_BEND = 1.0e4, 1.0, 100.0       # bar axial stiffness (x 1/L), crease and panel-bending stiffness per length
NSTEP = 40

# ---------------- TMP geometry ----------------
def tmp_dims(l, m, d, alpha, thM):
    a, t = np.radians(alpha), np.radians(thM)
    thG = 2*np.arctan(np.tan(a)*np.cos(t))                 # tan(thG/2) = tan(alpha) cos(thM)
    W = 2*l + d/np.tan(a) + 2*m*max(np.cos(thG), 0.0)
    B = 2*m*np.sin(thG) + d*np.cos(t)
    return thG, W, B

def tmp_column(l, m, d, alpha, thM, nrows):
    a, t = np.radians(alpha), np.radians(thM)
    thG = 2*np.arctan(np.tan(a)*np.cos(t))
    c = d/np.tan(a); ty, tz = d*np.cos(t), d*np.sin(t)
    mc, ms = m*np.cos(thG), m*np.sin(thG)
    verts, tris, pid = [], [], []
    def add(p): verts.append(p); return len(verts)-1
    F, R = [], []
    for k in range(nrows+1):
        z = k*tz; y0 = ty if k % 2 else 0.0
        hf = (2*l + c)/2 if k % 2 == 0 else (2*l - c)/2     # front sheet
        hr = (2*l - c)/2 if k % 2 == 0 else (2*l + c)/2     # rear sheet: mirrored and shifted by one row
        F.append([add((-hf-mc, y0, z)), add((-hf, y0+ms, z)), add((hf, y0+ms, z)), add((hf+mc, y0, z))])
        R.append([add((-hr-mc, y0, z)), add((-hr, y0-ms, z)), add((hr, y0-ms, z)), add((hr+mc, y0, z))])
    V = np.array(verts)
    Q = []                                                   # bonding points: crossing of front/rear outer edges
    for k in range(nrows):
        Q.append((add(tuple(0.5*(V[F[k][0]]+V[F[k+1][0]]))), add(tuple(0.5*(V[F[k][3]]+V[F[k+1][3]])))))
    panel = 0
    # bonding plates (the glued "overlapped side area"): per row and side, the flat rectangle whose diagonals are
    # the front and rear outer creases; they cross at Q. Corners Sf_k, Sr_k, Sf_k+1, Sr_k+1 (cyclic order).
    for k in range(nrows):
        for col, q in ((0, Q[k][0]), (3, Q[k][1])):
            ring = [F[k][col], R[k][col], F[k+1][col], R[k+1][col]]
            for j in range(4): tris.append((ring[j], ring[(j+1) % 4], q)); pid.append(panel)
            panel += 1
    for S in (F, R):
        for k in range(nrows):
            a0, a1, a2, a3 = S[k]; b0, b1, b2, b3 = S[k+1]; qL, qR = Q[k]
            for tr in [(a0, a1, qL), (a1, b1, qL), (b1, b0, qL)]: tris.append(tr); pid.append(panel)
            panel += 1
            for tr in [(a1, a2, b2), (a1, b2, b1)]: tris.append(tr); pid.append(panel)
            panel += 1
            for tr in [(a2, a3, qR), (a2, qR, b2), (b2, qR, b3)]: tris.append(tr); pid.append(panel)
            panel += 1
    return np.array(verts, float), tris, pid

# ---------------- bar-and-hinge model ----------------
def lammps_dihedral(xi, xj, xk, xl):
    """dihedral angle (deg) with LAMMPS's sign convention (checked against compute dihedral/local)"""
    b1, b2, b3 = xj-xi, xk-xj, xl-xk
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    m1 = np.cross(n1, b2/np.linalg.norm(b2))
    return -np.degrees(np.arctan2(np.dot(m1, n2), np.dot(n1, n2)))

def bar_and_hinge(V, tris, pid):
    edge = {}
    for t, (a, b, c) in enumerate(tris):
        for e in ((a, b), (b, c), (c, a)):
            edge.setdefault(frozenset(e), []).append(t)
    bonds = [(tuple(e), np.linalg.norm(V[list(e)[0]]-V[list(e)[1]])) for e in edge]
    hinges = []
    for e, ts in edge.items():
        if len(ts) < 2: continue
        j, k = tuple(e)
        pairs = []
        # same-panel pairs -> panel bending hinge; each further panel -> one fold hinge to the first triangle
        # (an outer crease of a sheet runs along a bonding-plate diagonal, so it borders 3 triangles)
        by_panel = {}
        for t in ts: by_panel.setdefault(pid[t], []).append(t)
        for p, tl in by_panel.items():
            if len(tl) == 2: pairs.append(("bend", tl[0], tl[1]))
        panels = list(by_panel)
        for p in panels[1:]:
            pairs.append(("fold", by_panel[panels[0]][0], by_panel[p][0]))
        for kind, t0, t1 in pairs:
            i = [v for v in tris[t0] if v not in e][0]; l = [v for v in tris[t1] if v not in e][0]
            hinges.append((kind, i, j, k, l, np.linalg.norm(V[j]-V[k])))
    return bonds, hinges

def write_data(path, V, bonds, hinges, phi0):
    lo, hi = V.min(0)-50, V.max(0)+50
    with open(path, "w") as f:
        f.write("TMP bar-and-hinge model\n\n%d atoms\n%d bonds\n%d dihedrals\n\n1 atom types\n%d bond types\n%d dihedral types\n\n"
                % (len(V), len(bonds), len(hinges), len(bonds), len(hinges)))
        for a, l_, h_ in zip("xyz", lo, hi): f.write(f"{l_:.6f} {h_:.6f} {a}lo {a}hi\n")
        f.write("\nMasses\n\n1 1.0\n\nAtoms # molecular\n\n")
        for n, p in enumerate(V, 1): f.write(f"{n} 1 1 {p[0]:.12f} {p[1]:.12f} {p[2]:.12f}\n")
        f.write("\nBond Coeffs # harmonic\n\n")
        for n, (e, r0) in enumerate(bonds, 1): f.write(f"{n} {K_BAR/r0:.10g} {r0:.12f}\n")
        f.write("\nDihedral Coeffs # quadratic\n\n")
        for n, (h, p0) in enumerate(zip(hinges, phi0), 1):
            K = (K_BEND if h[0] == "bend" else K_FOLD)*h[5]
            f.write(f"{n} {K:.10g} {p0:.12f}\n")
        f.write("\nBonds\n\n")
        for n, (e, r0) in enumerate(bonds, 1): i, j = tuple(e); f.write(f"{n} {n} {i+1} {j+1}\n")
        f.write("\nDihedrals\n\n")
        for n, h in enumerate(hinges, 1): f.write(f"{n} {n} {h[1]+1} {h[2]+1} {h[3]+1} {h[4]+1}\n")

def hinge_energy(V, hinges, phi0):
    """rigid-origami reference: hinge energy of a geometry (same expression LAMMPS uses)"""
    E = 0.0
    for h, p0 in zip(hinges, phi0):
        K = (K_BEND if h[0] == "bend" else K_FOLD)*h[5]
        dphi = (lammps_dihedral(V[h[1]], V[h[2]], V[h[3]], V[h[4]]) - p0 + 180) % 360 - 180
        E += K*np.radians(dphi)**2
    return E

INPUT = r"""# in.tmp_compress - quasi-static compression of a TMP column (bar-and-hinge model)
variable    data   index tmp.data
variable    strain index {strain}
variable    nstep  index {nstep}
units       lj
atom_style  molecular
boundary    f f f
bond_style  harmonic
dihedral_style quadratic
pair_style  soft 1.0
read_data   ${{data}}
pair_coeff  * * 0.0                 # panel contact off (set A > 0 to switch on for near-flat states)
special_bonds lj/coul 0 0 0
comm_modify cutoff 60.0
variable    zlo0 equal bound(all,zmin)
variable    zhi0 equal bound(all,zmax)
variable    H0 equal ${{zhi0}}-${{zlo0}}
region      rbot block INF INF INF INF INF $(v_zlo0+1e-6)
region      rtop block INF INF INF INF $(v_zhi0-1e-6) INF
group       bot region rbot
group       top region rtop
group       pin1 id {pin1}
group       pin2 id {pin2}
fix         fbot bot setforce NULL NULL 0.0      # frictionless platens
fix         ftop top setforce NULL NULL 0.0
fix         fp1 pin1 setforce 0.0 0.0 0.0       # remove rigid-body translation
fix         fp2 pin2 setforce NULL 0.0 0.0      # remove rigid-body rotation about z
variable    dz equal ${{strain}}*${{H0}}/${{nstep}}
variable    Fz equal f_ftop[3]                  # force of the column on the top platen (+ = resists compression)
variable    H  equal bound(all,zmax)-bound(all,zmin)
variable    W  equal bound(all,xmax)-bound(all,xmin)
variable    B  equal bound(all,ymax)-bound(all,ymin)
compute     pe all pe
thermo_style custom step pe v_H v_Fz
thermo_modify norm no
min_style   cg
run 0
print "step H W B energy Fz" file tmp_lammps_log.txt screen no
print "0 ${{H}} ${{W}} ${{B}} $(c_pe) 0" append tmp_lammps_log.txt screen no
write_dump all custom tmp_dump.lammpstrj id x y z
label       loop
variable    i loop ${{nstep}}
  displace_atoms top move 0 0 -${{dz}}
  minimize  0 1e-12 100000 1000000
  run 0
  print "$i ${{H}} ${{W}} ${{B}} $(c_pe) ${{Fz}}" append tmp_lammps_log.txt screen no
  write_dump all custom tmp_dump.lammpstrj id x y z modify append yes
next        i
jump        SELF loop
"""

def main(write_only=False):
    V, tris, pid = tmp_column(L_, M_, D_, ALPHA, THM0, NROWS)
    bonds, hinges = bar_and_hinge(V, tris, pid)
    phi0 = [lammps_dihedral(V[h[1]], V[h[2]], V[h[3]], V[h[4]]) for h in hinges]
    write_data("tmp.data", V, bonds, hinges, phi0)
    bot = np.where(np.isclose(V[:, 2], V[:, 2].min()))[0]
    pin1 = bot[np.argmin(V[bot, 0])] + 1; pin2 = bot[np.argmax(V[bot, 0])] + 1
    H0 = NROWS*D_*np.sin(np.radians(THM0)); strain = 1 - np.sin(np.radians(THM_END))/np.sin(np.radians(THM0))
    open("in.tmp_compress", "w").write(INPUT.format(strain=f"{strain:.10f}", nstep=NSTEP, pin1=pin1, pin2=pin2))
    print(f"TMP column: {NROWS} rows, {len(V)} atoms, {len(bonds)} bars, "
          f"{sum(h[0]=='fold' for h in hinges)} fold hinges, {sum(h[0]=='bend' for h in hinges)} panel hinges; "
          f"H0 = {H0:.3f}, target strain = {strain:.4f}")
    if write_only: return
    try:                                   # some pip builds of LAMMPS need MPI loaded first
        import ctypes, glob
        for f in glob.glob(sys.prefix + "/lib/libmpi.so.12"): ctypes.CDLL(f, mode=ctypes.RTLD_GLOBAL)
    except OSError: pass
    import lammps
    lmp = lammps.lammps(cmdargs=["-log", "tmp_lammps.log", "-screen", "none"])
    lmp.file("in.tmp_compress"); lmp.close()
    sim = np.loadtxt("tmp_lammps_log.txt", skiprows=1)
    # rigid-origami reference along the same heights
    rows = []
    for step, H, W, B, E, Fz in sim:
        thM = np.degrees(np.arcsin(H/(NROWS*D_)))
        thG, Wf, Bf = tmp_dims(L_, M_, D_, ALPHA, thM)
        Vr, _, _ = tmp_column(L_, M_, D_, ALPHA, thM, NROWS)
        Er = hinge_energy(Vr, hinges, phi0)
        rows.append((step, H, 1 - H/H0, 90 - thM, W, Wf, B, Bf, E, Er, Fz))
    out = np.array(rows)
    # force from the rigid-origami energy: F = -dE/dH (central differences)
    Fr = -np.gradient(out[:, 9], out[:, 1])
    out = np.column_stack([out, Fr])
    hdr = "step,H,strain,half_main_fold_deg,W_sim,W_theory,B_sim,B_theory,E_sim,E_theory,Fz_sim,Fz_theory"
    np.savetxt("tmp_compression.csv", out, delimiter=",", header=hdr, comments="", fmt="%.10g")
    print("max |W_sim - W_theory| =", np.abs(out[:, 4]-out[:, 5]).max(),
          " max |B_sim - B_theory| =", np.abs(out[:, 6]-out[:, 7]).max(),
          " max relative energy difference =", np.abs(out[1:, 8]-out[1:, 9]).max()/out[1:, 9].max())
    return out

if __name__ == "__main__":
    main(write_only="--write-only" in sys.argv)
