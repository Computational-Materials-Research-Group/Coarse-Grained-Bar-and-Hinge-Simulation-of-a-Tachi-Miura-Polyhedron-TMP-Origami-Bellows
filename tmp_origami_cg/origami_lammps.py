
"""
origami_lammps.py - bar-and-hinge coarse-grained origami models for LAMMPS.

Mapping (Schenk & Guest 2011; Filipov, Liu, Tachi, Schenk, Paulino 2017 "Bar and hinge models
for scalable analysis of origami"):
  vertex of the crease pattern            -> LAMMPS atom
  crease / boundary edge                  -> bond type 1 (stiff harmonic bar: panel stretching)
  panel diagonal (quad split in 2 tris)   -> bond type 2 (stiff harmonic bar: panel shear)
  dihedral across a fold line             -> fold hinge, dihedral_style quadratic, K = k_fold * crease length
  dihedral across a panel diagonal        -> panel bending hinge, quadratic, K = k_bend * diagonal length
Rest angles are taken from the input geometry, so the input state is stress-free.

Input: vertices (N,3) and quadrilateral panels (M,4, counter-clockwise or clockwise, consistent).
Any rigid-foldable pattern (Miura-ori, TMP sheets, Kresling...) can be passed in this form.
"""
import numpy as np

def lammps_dihedral(xi, xj, xk, xl):
    """Dihedral angle in degrees with the sign convention LAMMPS uses (range -180..180).
    Checked against compute dihedral/local and zero dihedral_style quadratic energy at the rest state."""
    b1 = xj - xi; b2 = xk - xj; b3 = xl - xk
    n1 = np.cross(b1, b2); n2 = np.cross(b2, b3)
    m1 = np.cross(n1, b2 / np.linalg.norm(b2))
    x = np.dot(n1, n2); y = np.dot(m1, n2)
    return -np.degrees(np.arctan2(y, x))

def bar_and_hinge(verts, quads, k_bar=1e4, k_fold=1.0, k_bend=100.0):
    verts = np.asarray(verts, float)
    tris, diag = [], set()
    for q in quads:
        a, b, c, d = q
        # split along the shorter diagonal (Filipov et al. recommend this for panel bending)
        if np.linalg.norm(verts[a]-verts[c]) <= np.linalg.norm(verts[b]-verts[d]):
            tris += [(a, b, c), (a, c, d)]; diag.add(frozenset((a, c)))
        else:
            tris += [(a, b, d), (b, c, d)]; diag.add(frozenset((b, d)))
    # edges -> adjacent triangles
    edge_tris = {}
    for t, (a, b, c) in enumerate(tris):
        for e in ((a, b), (b, c), (c, a)):
            edge_tris.setdefault(frozenset(e), []).append(t)
    bonds = []
    for e in edge_tris:
        i, j = tuple(e)
        bonds.append((2 if e in diag else 1, i, j, np.linalg.norm(verts[i]-verts[j])))
    dihedrals = []
    for e, ts in edge_tris.items():
        if len(ts) != 2:
            continue                      # boundary edge: no hinge
        j, k = tuple(e)
        i = [v for v in tris[ts[0]] if v not in e][0]
        l = [v for v in tris[ts[1]] if v not in e][0]
        phi0 = lammps_dihedral(verts[i], verts[j], verts[k], verts[l])
        length = np.linalg.norm(verts[j]-verts[k])
        kind = "bend" if e in diag else "fold"
        K = (k_bend if kind == "bend" else k_fold) * length
        dihedrals.append((kind, i, j, k, l, phi0, K))
    return dict(verts=verts, bonds=bonds, dihedrals=dihedrals, k_bar=k_bar)

def write_data(model, path, pad=5.0):
    v = model["verts"]; lo = v.min(0) - pad; hi = v.max(0) + pad
    B = model["bonds"]; D = model["dihedrals"]
    with open(path, "w") as f:
        f.write("bar-and-hinge origami model\n\n")
        f.write(f"{len(v)} atoms\n{len(B)} bonds\n{len(D)} dihedrals\n\n")
        f.write(f"1 atom types\n{len(B)} bond types\n{len(D)} dihedral types\n\n")
        for a, (l_, h_) in zip("xyz", zip(lo, hi)):
            f.write(f"{l_:.6f} {h_:.6f} {a}lo {a}hi\n")
        f.write("\nMasses\n\n1 1.0\n\nAtoms # molecular\n\n")
        for n, p in enumerate(v, 1):
            f.write(f"{n} 1 1 {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n")
        # one bond / dihedral type per element keeps each rest length / angle exact
        f.write("\nBond Coeffs # harmonic\n\n")
        for n, (t, i, j, r0) in enumerate(B, 1):
            f.write(f"{n} {model['k_bar']/r0:.10g} {r0:.10f}\n")   # axial stiffness ~ EA/L
        f.write("\nDihedral Coeffs # quadratic\n\n")
        for n, (kind, i, j, k, l, phi0, K) in enumerate(D, 1):
            f.write(f"{n} {K:.10g} {phi0:.10f}\n")
        f.write("\nBonds\n\n")
        for n, (t, i, j, r0) in enumerate(B, 1):
            f.write(f"{n} {n} {i+1} {j+1}\n")
        f.write("\nDihedrals\n\n")
        for n, (kind, i, j, k, l, phi0, K) in enumerate(D, 1):
            f.write(f"{n} {n} {i+1} {j+1} {k+1} {l+1}\n")
    fold_ids = [n for n, d in enumerate(D, 1) if d[0] == "fold"]
    return fold_ids

def miura_sheet(a=1.0, b=1.0, alpha_deg=60.0, theta_deg=60.0, nx=4, ny=4):
    """Miura-ori sheet, closed form (Schenk & Guest 2013, PNAS 110:3276).
    a, b: panel sides; alpha: sector angle; theta: fold angle of panels w.r.t. the x-y plane."""
    al, th = np.radians(alpha_deg), np.radians(theta_deg)
    H = a*np.sin(th)*np.sin(al)
    S = b*np.cos(th)*np.tan(al)/np.sqrt(1+np.cos(th)**2*np.tan(al)**2)
    L = a*np.sqrt(1-np.sin(th)**2*np.sin(al)**2)
    V = b/np.sqrt(1+np.cos(th)**2*np.tan(al)**2)
    idx = {}; verts = []
    for i in range(2*nx+1):          # along x: zig-zag crease direction
        for j in range(2*ny+1):      # along y
            x = i*S
            y = j*L + (V if i % 2 else 0.0)
            z = H if j % 2 else 0.0
            idx[(i, j)] = len(verts); verts.append((x, y, z))
    quads = [(idx[(i,j)], idx[(i+1,j)], idx[(i+1,j+1)], idx[(i,j+1)])
             for i in range(2*nx) for j in range(2*ny)]
    return np.array(verts), quads
