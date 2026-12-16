#!/usr/bin/env python3
"""
tmp_postprocess.py - outputs after `python tmp_lammps_run.py` has run (same folder).

Writes
  tmp_crease_energy.csv   crease (fold-hinge) energy per vertex, one row per frame
  tmp_mesh_vtk/ + .zip    panel meshes, one VTK file per frame, for OVITO / ParaView
  tmp_validation.png      force and width/breadth against rigid-origami theory
  tmp_shape.png           shaded column at start and end, closed cross-section
Needs: numpy, pandas, matplotlib; tmp_lammps_run.py, tmp_dump.lammpstrj, tmp_compression.csv in this folder.
"""
import os, shutil, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import sys
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
import tmp_lammps_run as tm

# ---------- model (same construction as the simulation) ----------
V0, T, P = tm.tmp_column(tm.L_, tm.M_, tm.D_, tm.ALPHA, tm.THM0, tm.NROWS)
bonds, hinges = tm.bar_and_hinge(V0, T, P)
phi0 = np.array([tm.lammps_dihedral(V0[h[1]], V0[h[2]], V0[h[3]], V0[h[4]]) for h in hinges])
K = np.array([(tm.K_BEND if h[0] == "bend" else tm.K_FOLD) * h[5] for h in hinges])
fold = np.array([h[0] == "fold" for h in hinges])
nplate = 2 * tm.NROWS                       # bonding plates are built first in tmp_column
def kind(p): return "plate" if p < nplate else ("front" if (p - nplate) < 3 * tm.NROWS else "rear")

# ---------- trajectory ----------
def read_dump(path):
    frames, lines, i = [], open(path).read().split("\n"), 0
    while i < len(lines):
        if lines[i].startswith("ITEM: NUMBER OF ATOMS"):
            n = int(lines[i + 1]); blk = np.array([list(map(float, l.split())) for l in lines[i + 7:i + 7 + n]])
            X = np.zeros((n, 3)); X[blk[:, 0].astype(int) - 1] = blk[:, 1:]; frames.append(X); i += 7 + n
        else:
            i += 1
    return frames
frames = read_dump("tmp_dump.lammpstrj")
assert np.abs(frames[0] - V0).max() < 1e-3, "dump does not match the model in tmp_lammps_run.py (rerun it)"

# ---------- 1. crease energy per vertex ----------
Ev = np.zeros((len(frames), len(V0)))
for f, X in enumerate(frames):
    for h, k, p0, isf in zip(hinges, K, phi0, fold):
        if not isf: continue
        phi = tm.lammps_dihedral(X[h[1]], X[h[2]], X[h[3]], X[h[4]])
        e = k * np.radians((phi - p0 + 180) % 360 - 180) ** 2
        Ev[f, h[2]] += e / 2; Ev[f, h[3]] += e / 2     # shared by the crease's two end vertices
np.savetxt("tmp_crease_energy.csv", Ev, delimiter=",", fmt="%.4g",
           header=",".join(f"v{j + 1}" for j in range(Ev.shape[1])), comments="")
print("crease energy at the last frame: min %.1f, max %.1f" % (Ev[-1].min(), Ev[-1].max()))

# ---------- 2. panel meshes (VTK) ----------
def poly_of(p):
    vs = sorted(set(i for t, q in zip(T, P) if q == p for i in t))
    X = V0[vs]; c = X.mean(0); n = np.linalg.svd(X - c)[2][-1]
    u = X[0] - c; u -= np.dot(u, n) * n; u /= np.linalg.norm(u); w = np.cross(n, u)
    keep = [i for i, x in enumerate(X) if np.linalg.norm(x - c) > 1e-6]     # drop a plate's centre point
    ang = np.arctan2((X[keep] - c) @ w, (X[keep] - c) @ u)
    return [vs[keep[i]] for i in np.argsort(ang)]
polys = [(kind(p), poly_of(p)) for p in sorted(set(P))]
rgb = {"front": (0.55, 0.72, 0.90), "rear": (0.95, 0.75, 0.52), "plate": (0.60, 0.60, 0.60)}
tris = [(k, (pp[0], pp[j], pp[j + 1])) for k, pp in polys for j in range(1, len(pp) - 1)]
shutil.rmtree("tmp_mesh_vtk", ignore_errors=True); os.makedirs("tmp_mesh_vtk")
for f, X in enumerate(frames):
    with open(f"tmp_mesh_vtk/tmp_mesh.{f:03d}.vtk", "w") as fh:
        fh.write("# vtk DataFile Version 3.0\nTMP panels\nASCII\nDATASET POLYDATA\n")
        fh.write(f"POINTS {len(X)} float\n" + "\n".join(f"{p[0]:.5f} {p[1]:.5f} {p[2]:.5f}" for p in X) + "\n")
        fh.write(f"POLYGONS {len(tris)} {4 * len(tris)}\n" + "\n".join(f"3 {a} {b} {c}" for _, (a, b, c) in tris) + "\n")
        fh.write(f"CELL_DATA {len(tris)}\nCOLOR_SCALARS color 3\n" + "\n".join("%.3f %.3f %.3f" % rgb[k] for k, _ in tris) + "\n")
shutil.make_archive("tmp_mesh_vtk", "zip", "tmp_mesh_vtk")
print("VTK frames written:", len(frames))

# ---------- 3. validation figure ----------
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 8, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left"})
df = pd.read_csv("tmp_compression.csv")
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8))
ax = axs[0]
ax.plot(df.strain, df.Fz_theory, color="#9A9A9A", lw=2.2, label="rigid-origami theory", zorder=1)
ax.plot(df.strain, df.Fz_sim, "o", ms=3.5, color="#1f5fbf", label="LAMMPS bar-and-hinge", zorder=2)
ax.set_xlabel("Axial strain"); ax.set_ylabel("Axial force (crease-stiffness units)")
ax.set_title("Force rises steadily as the TMP column folds"); ax.legend(loc="lower right"); ax.margins(0.04)
ax.text(-0.18, 1.02, "a", transform=ax.transAxes, fontweight="bold", fontsize=10)
ax = axs[1]
for col, lab, mk, cl, tc in [("W", "width W", "o", "#1f5fbf", "#1f5fbf"), ("B", "breadth B", "s", "#c25e00", "#a04d00")]:
    ax.plot(df.strain, df[f"{col}_theory"], color="#9A9A9A", lw=2.2, zorder=1)
    ax.plot(df.strain, df[f"{col}_sim"], mk, ms=3.5, color=cl, zorder=2)
    ax.annotate(lab, (df.strain.iloc[-1], df[f"{col}_sim"].iloc[-1]), xytext=(6, 0), textcoords="offset points", va="center", color=tc)
ax.set_xlabel("Axial strain"); ax.set_ylabel("Cross-section size (mm)"); ax.set_title("Width shrinks while breadth grows")
ax.text(0.30, 0.97, "grey lines: published TMP formulas\nmarkers: simulation", transform=ax.transAxes, fontsize=8, color="#6B6B6B", va="top")
ax.set_xlim(-0.03, 0.82); ax.margins(y=0.06)
ax.text(-0.18, 1.02, "b", transform=ax.transAxes, fontweight="bold", fontsize=10)
fig.tight_layout(); fig.savefig("tmp_validation.png"); plt.close(fig)

# ---------- 4. shape figure ----------
base = {k: np.array(v) for k, v in {"front": (0.55, 0.72, 0.90), "rear": (0.95, 0.75, 0.52), "plate": (0.70, 0.70, 0.70)}.items()}
light = np.array([-0.4, -0.7, 0.6]); light /= np.linalg.norm(light)
lo, hi = np.min([X.min(0) for X in frames], 0), np.max([X.max(0) for X in frames], 0)
span = (hi - lo).max() / 2; ctr = (hi + lo) / 2
def draw(ax, X, title):
    pp, cc = [], []
    for k, poly in polys:
        Pp = X[poly]; n = np.linalg.svd(Pp - Pp.mean(0))[2][-1]
        pp.append(Pp); cc.append(np.clip(base[k] * (0.55 + 0.45 * abs(np.dot(n, light))), 0, 1))
    ax.add_collection3d(Poly3DCollection(pp, facecolors=cc, edgecolors="#2b2b2b", linewidths=0.5))
    ax.set_xlim(ctr[0] - span, ctr[0] + span); ax.set_ylim(ctr[1] - span, ctr[1] + span); ax.set_zlim(0, hi[2])
    ax.set_box_aspect((1, 1, hi[2] / (2 * span))); ax.view_init(elev=16, azim=-58); ax.set_axis_off(); ax.set_title(title)
fig = plt.figure(figsize=(7.2, 3.9))
draw(fig.add_subplot(1, 3, 1, projection="3d"), frames[0], f"Start, H = {np.ptp(frames[0][:, 2]):.0f} mm")
draw(fig.add_subplot(1, 3, 2, projection="3d"), frames[-1], f"{df.strain.iloc[-1]:.0%} compressed, H = {np.ptp(frames[-1][:, 2]):.0f} mm")
ax3 = fig.add_subplot(1, 3, 3); X = frames[0]
F0, R0 = [0, 1, 2, 3], [4, 5, 6, 7]                  # crease level 0: front and rear vertex ids
ring = F0 + [R0[3], R0[2], R0[1], R0[0], F0[0]]
ax3.fill(X[ring, 0], X[ring, 1], color="#eeeeee", zorder=0)
ax3.plot(X[F0, 0], X[F0, 1], color="#1f5fbf", lw=1.8); ax3.plot(X[R0, 0], X[R0, 1], color="#a04d00", lw=1.8)
for a, b in ((F0[0], R0[0]), (F0[3], R0[3])):
    ax3.plot(X[[a, b], 0], X[[a, b], 1], color="#6B6B6B", lw=3.0, solid_capstyle="butt")
ax3.set_aspect("equal"); ax3.set_xlabel("x (mm)"); ax3.set_ylabel("y (mm)"); ax3.set_title("Closed cross-section (crease level 0)"); ax3.margins(0.08)
fig.text(0.5, 0.03, "blue: front sheet   orange: rear sheet   grey: glued bonding plates joining the two sheets at the sides",
         ha="center", fontsize=7, color="#6B6B6B")
fig.subplots_adjust(wspace=0.05, left=0.0, right=0.98, bottom=0.12)
fig.savefig("tmp_shape.png"); plt.close(fig)
print("written: tmp_crease_energy.csv, tmp_mesh_vtk/, tmp_mesh_vtk.zip, tmp_validation.png, tmp_shape.png")
