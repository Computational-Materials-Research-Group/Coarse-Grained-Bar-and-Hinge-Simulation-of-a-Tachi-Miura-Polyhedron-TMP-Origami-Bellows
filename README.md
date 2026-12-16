# Coarse-Grained Bar-and-Hinge Simulation of a Tachi–Miura Polyhedron (TMP) Origami Bellows

![LAMMPS](https://img.shields.io/badge/LAMMPS-Bar--and--Hinge-blue?style=for-the-badge)
![Structure](https://img.shields.io/badge/Origami-Tachi--Miura%20Polyhedron-black?style=for-the-badge)
![Column](https://img.shields.io/badge/TMP%20Column-3%20Unit%20Cells-orange?style=for-the-badge)
![Loading](https://img.shields.io/badge/Compression-66.6%25%20Strain-red?style=for-the-badge)
![Model](https://img.shields.io/badge/dihedral%20quadratic-Fold%20Hinges-purple?style=for-the-badge)
![Solver](https://img.shields.io/badge/minimize%20cg-Quasi--Static-teal?style=for-the-badge)
![Python](https://img.shields.io/badge/Python-Geometry%20Builder-yellow?style=for-the-badge)
![OVITO](https://img.shields.io/badge/OVITO-Visualization-green?style=for-the-badge)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25309071-blue?style=for-the-badge)](https://doi.org/10.5281/zenodo.25309071)
[![License: CC BY-NC 4.0](https://img.shields.io/badge/License-CC%20BY--NC%204.0-lightgrey?style=for-the-badge)](http://creativecommons.org/licenses/by-nc/4.0/)

A coarse-grained **simulation of a Tachi–Miura polyhedron (TMP) origami bellows under quasi-static axial compression to 66.6 % strain**, using LAMMPS. Pressing the bellows down folds every crease at once: the column gets narrower in one direction and wider in the other while it flattens.

**How the structure is built**
- The column is 3 TMP unit cells (6 rows of panels) of the paper bellows of Yasuda et al. (2013): α = 45°, l = m = d = 30 mm.
- Each cell is made of two identical crease patterns, a front and a rear sheet. The rear sheet is the mirror image of the front, shifted by one row.
- The two sheets are glued along their sides by flat **bonding plates**, one per row and side. The outer creases of the two sheets are the plate's two diagonals, which is why they cross at the point Q.
- Every vertex of the crease pattern is a bead. Every panel edge and panel diagonal is a stiff bar (`bond_style harmonic`). Every crease is a rotational spring (`dihedral_style quadratic`).
- The rest angle of every hinge is taken from the starting geometry, so the folded structure starts stress-free.

**What the simulation captures**
- the **rigid-folding mechanism** of the TMP: the simulated shape follows the exact folding solution to within 0.17 mm in width and 0.14 mm in breadth over the whole run;
- the **coupled change of shape**: under 66.6 % axial strain the width shrinks by 16.9 % and the breadth grows by 15.4 %;
- the **force–strain curve** that follows from crease folding, within 1.0 % of rigid-origami theory at every step;
- **where the folding energy is stored**: per-vertex crease energy, which varies twelvefold over the column at full compression.

<img width="1920" height="1080" alt="tmp" src="https://github.com/user-attachments/assets/a8538220-b258-4442-835c-e23cc21e2b06" />


---

## Physics

The simulation captures the compression response of a TMP at the crease scale:

- **Panels:** each panel is split into triangles. Bars on the edges and on the panel diagonals keep the panel flat and rigid. A stiff hinge across each panel diagonal resists panel bending.
- **Creases:** each crease is a dihedral spring with stiffness proportional to the crease length (Filipov et al., 2017).
- **Geometry:** a Python script builds the TMP directly from its published kinematics. No external CAD files are used.
- **Bonding:** front and rear sheets are joined by flat bonding plates (the glued "overlapped side area" of the paper model). Each plate is a rectangle whose diagonals are the front and rear outer creases. This closes the bellows at every crease level.
- **Contact:** off by default. Switch on soft panel repulsion (`pair_coeff * * A`) for compression close to fully flat.
- **Loading:** displacement-controlled and quasi-static. The top layer of vertices moves down in 40 steps, and the energy is minimised (conjugate gradient) after each step.
- **Platens:** frictionless. The bottom and top vertex layers are held in z and free to slide in x and y.
- **Rigid-body modes:** one bottom vertex is pinned, and a second bottom vertex is held in y and z.
- **Measurements:** height H, width W (x extent), breadth B (y extent), total energy and the z force on the top platen at every step.

Before loading, two checks were run on the geometry: every panel, including the bonding plates, keeps its edge and diagonal lengths to within 10⁻¹⁴ mm between two fold states; and no panel passes through another at any fold state from θM = 75° to 5°.

---

## Loading Regime

Units are LAMMPS `lj`, used as a consistent set: lengths in mm, crease stiffness `K_FOLD` in energy per (rad² · mm), force in energy per mm.

| Process                                     | This Simulation                                   |
| ------------------------------------------- | ------------------------------------------------- |
| Inertia and wave propagation                | Not modelled (energy minimisation, no dynamics)   |
| Quasi-static folding                        | Yes: 40 displacement steps, each fully relaxed    |
| Rate effects, damping                       | No                                                |
| Strain at the end of the run                | 66.6 % (half main-fold angle 44.4° → 76.2°)       |

Because each step is a full energy minimisation, the result has no rate dependence. To study impact or wave propagation, replace `minimize` with `fix nve` and a damping fix.

---

## TMP Geometry

The cell is set by three lengths and one angle (Yasuda & Yang, 2015).

- **Main creases:** horizontal creases, one every d along the sheet.
- **Sub creases:** inclined at α; they zig-zag so that the central panels are trapezoids and the side panels are parallelograms.
- **Folding:** the row tilt θM and the in-plane hexagon angle θG are tied by tan(θG/2) = tan α · cos θM, so the cell has one degree of freedom.
- **Bonding plates:** rectangles of size (d cot α) × d between the two sheets' outer creases, one per row and side.

| Parameter            | Script variable | Default  | Role                                                       |
| -------------------- | --------------- | -------- | ---------------------------------------------------------- |
| Central half length  | `L_`            | 30.0 mm  | l: central main-crease segment is 2l ± d cot α             |
| Side length          | `M_`            | 30.0 mm  | m: side main-crease segment                                |
| Row length           | `D_`            | 30.0 mm  | d: distance between main creases in the flat sheet         |
| Sub-crease angle     | `ALPHA`         | 45°      | α: inner angle of the parallelogram                        |
| Start state          | `THM0`          | 45.6°    | row tilt at the start (= 90° − half main-fold angle 44.4°) |
| End state            | `THM_END`       | 13.8°    | row tilt at the end (= 90° − 76.2°)                        |
| Rows                 | `NROWS`         | 6        | 2 rows = 1 unit cell (3 cells)                             |
| Bar stiffness        | `K_BAR`         | 1 × 10⁴  | axial bar stiffness, applied as K_BAR / L per bar          |
| Crease stiffness     | `K_FOLD`        | 1.0      | per unit crease length                                     |
| Panel bending        | `K_BEND`        | 100      | per unit diagonal length (100 × crease stiffness)          |
| Steps                | `NSTEP`         | 40       | displacement increments                                    |

The builder prints the number of atoms, bars, fold hinges and panel hinges, the starting height and the target strain.

---

## Geometry

```
One TMP sheet, flat (front and rear sheets are the same pattern)

   ----+--------+-------------------+--------+----   main crease (horizontal)
        \ side   \     central       /  side /
         \ m      \   trapezoid     /   m   /        sub creases inclined at alpha
   -------+--------+---------------+-------+------   main crease
         /        /                 \       \
   ...  (rows repeat; each row tilts by thM when folded)

One crease level, seen from above (closed cross-section)

      front sheet:   ____________________
                    /                    \
   plate ========= o                      o ========= plate   (bonding plates join the
                    \__________/  ...                           two sheets at the sides)
      rear sheet:        (narrower at this level, wider at the next)

Column: 3 unit cells (6 rows)

z = H    =========================   <- top vertex layer: moves down, free in x and y
         \/\/\/  TMP bellows  /\/\/\
         /\/\/\  6 rows       \/\/\/
z = 0    =========================   <- bottom vertex layer: fixed in z, free in x and y

x: width W        y: breadth B        z: height H (compression axis)
Boundary: f f f (no periodic images)
```

- **Column**: 3 unit cells, H₀ = 128.6 mm, W₀ = 110.6 mm, B₀ = 77.4 mm
- **Panels**: 36 sheet panels + 12 bonding plates
- **Model size**: 68 atoms, 212 bars, 112 fold hinges, 108 panel hinges

---

## Simulation Phases

| Phase       | Steps                       | Strain      | Description                                                  |
| ----------- | --------------------------- | ----------- | ------------------------------------------------------------ |
| Geometry    | -                           | -           | Python builds the TMP and writes `tmp.data`, `in.tmp_compress` |
| Compression | 40 displacement steps       | 0 → 66.6 %  | Top layer moves down by 2.14 mm per step; minimisation after each |
| Post-processing | -                       | -           | Comparison with theory (`tmp_compression.csv`); `tmp_postprocess.py` for energy, meshes, figures |

There is no relaxation stage: the structure is built stress-free (starting energy 1 × 10⁻¹⁰) and loaded straight away. The full run took about 4 minutes on one core.

---

## Key Event Timeline

There is one dump frame per displacement step (frame 0 = start, frame 40 = 66.6 % strain). Values from the default run (`tmp_compression.csv`):

| Frame | Strain  | Half main-fold angle | Force (sim / theory) | Width W, mm (sim / theory) | Breadth B, mm (sim / theory) |
| ----- | ------- | -------------------- | -------------------- | -------------------------- | ---------------------------- |
| 0     | 0 %     | 44.4°                | 0 / –                | 110.56 / 110.56            | 77.36 / 77.36                |
| 10    | 16.7 %  | 53.5°                | 26.87 / 26.91        | 103.00 / 102.93            | 82.69 / 82.69                |
| 20    | 33.3 %  | 61.5°                | 43.89 / 43.98        | 97.79 / 97.68              | 85.92 / 85.88                |
| 30    | 50.0 %  | 69.1°                | 56.92 / 57.14        | 94.23 / 94.10              | 87.96 / 87.88                |
| 40    | 66.6 %  | 76.2°                | 68.05 / 68.28        | 91.92 / 91.76              | 89.25 / 89.11                |

Force is in crease-stiffness units (multiply by your crease stiffness per unit length).

---

## Material Parameters

### Bars and Hinges

| Element               | LAMMPS style             | Stiffness                         | Rest value                |
| --------------------- | ------------------------ | --------------------------------- | ------------------------- |
| Panel edge / diagonal | `bond_style harmonic`    | K = K_BAR / L₀                    | L₀ from start geometry    |
| Fold hinge (crease)   | `dihedral_style quadratic` | K = K_FOLD × crease length      | φ₀ from start geometry    |
| Panel bending hinge   | `dihedral_style quadratic` | K = K_BEND × diagonal length    | φ₀ from start geometry    |

The rest angles use LAMMPS's own dihedral sign convention; this was checked against `compute dihedral/local`.

### Solver

| Parameter             | Value                                  |
| --------------------- | -------------------------------------- |
| Minimiser             | `min_style cg`                         |
| Force tolerance       | 1 × 10⁻¹²                              |
| Max iterations / step | 100,000 (1,000,000 force evaluations)  |
| Pair interactions     | `pair_style soft`, off (A = 0) by default |
| Special bonds         | `lj/coul 0 0 0`                        |
| Communication cutoff  | 60 mm                                  |

### Boundary Conditions

| Group   | Condition                                   | Description                                    |
| ------- | ------------------------------------------- | ---------------------------------------------- |
| `bot`   | `fix setforce NULL NULL 0`                  | Bottom vertex layer, fixed in z, frictionless  |
| `top`   | `displace_atoms` + `fix setforce NULL NULL 0` | Top vertex layer, moved down step by step   |
| `pin1`  | `fix setforce 0 0 0`                        | One bottom vertex, pinned                       |
| `pin2`  | `fix setforce NULL 0 0`                     | Second bottom vertex, removes rotation about z |
| All     | `boundary f f f`                            | No periodic images                             |

---

## Governing Equations

### TMP Kinematics

```
row tilt (from horizontal)      thM ;  half main-fold angle = 90 deg - thM
hexagon angle                   tan(thG / 2) = tan(alpha) * cos(thM)
height of n rows                H = n * d * sin(thM)
width                           W = 2 l + d cot(alpha) + 2 m max(cos thG, 0)
breadth                         B = 2 m sin(thG) + d cos(thM)
row translation (left half)     t = ( +- d cot alpha,  +- d cos thM,  d sin thM )
```

### Bar-and-Hinge Energy

```
E = sum_bars    K_b (r - r0)^2
  + sum_hinges  K_h (phi - phi0)^2          (phi in radians, wrapped to [-pi, pi])
```

### Strain, Force and Theory

```
eps(t)       = 1 - H(t) / H0                   compressive strain
F_sim(t)     = z force of the structure on the top platen (from fix setforce)
E_theory(H)  = hinge energy of the exact rigid-folding geometry at height H
F_theory(H)  = - dE_theory / dH                (central differences)
```

### Crease Energy per Vertex

```
each fold hinge's energy K_h (phi - phi0)^2 is shared equally by the two end vertices of its crease
```

---

## Group Definitions

```
bot    <- vertices with z = z_min           (bottom platen)
top    <- vertices with z = z_max           (top platen, moved down)
pin1   <- one bottom vertex                 (fully fixed)
pin2   <- a second bottom vertex            (fixed in y and z)
```

---

## Output Files

| File                         | Frequency     | Content                                                                 |
| ---------------------------- | ------------- | ----------------------------------------------------------------------- |
| `tmp.data`                   | once          | TMP model (atom_style molecular) with bars and hinges                   |
| `in.tmp_compress`            | once          | LAMMPS input written by the script                                      |
| `tmp_lammps_log.txt`         | every step    | step, H, W, B, energy, Fz                                               |
| `tmp_lammps.log`             | every step    | Full LAMMPS log                                                         |
| `tmp_dump.lammpstrj`         | every step    | id, x, y, z (41 frames)                                                 |
| `tmp_compression.csv`        | after run     | step, H, strain, fold angle, W, B, energy and force: simulation and theory |
| `tmp_crease_energy.csv`      | `tmp_postprocess.py` | Crease energy per vertex (41 frames × 68 vertices)                      |
| `tmp_mesh_vtk/`, `.zip`      | `tmp_postprocess.py` | Panel meshes, one VTK file per frame (`tmp_mesh.000.vtk` … `.040.vtk`)  |
| `tmp_validation.png`         | `tmp_postprocess.py` | Force–strain and W, B against theory                                    |
| `tmp_shape.png`              | `tmp_postprocess.py` | Shaded column at start and end, closed cross-section                    |

---

## Repository Structure

```
tmp_origami_cg/
|
|-- tmp_lammps_run.py           # Builds the TMP, writes tmp.data + in.tmp_compress, runs LAMMPS, compares with theory
|-- tmp_postprocess.py          # Crease energy, VTK panel meshes, tmp_validation.png, tmp_shape.png
|-- view_tmp_ovito.py           # OVITO Pro: loads the panel meshes as an animation
|-- view_tmp_energy_ovito.py    # OVITO Pro: same, coloured by crease energy (per-frame or global scale)
|-- origami_lammps.py           # General bar-and-hinge builder + Miura-ori sheet (validation case)
|-- in.compress                 # General z-compression input for any bar-and-hinge data file
|-- README.md                   # This file
|
|-- tmp_validation.png          # Force and dimensions against theory
|-- tmp_shape.png               # Folded column, start and end
|
|-- sample_run/                 # tmp.data, in.tmp_compress, tmp_dump.lammpstrj, logs, CSV files, tmp_mesh_vtk/
```

---

## How to Run

### Requirements

- LAMMPS with the **MOLECULE** and **EXTRA-MOLECULE** packages (for `dihedral_style quadratic`): <https://www.lammps.org>
- Python 3 with numpy, pandas, matplotlib and the LAMMPS Python module (`pip install lammps`)
- OVITO for visualization: <https://www.ovito.org> (OVITO Pro for the `view_*.py` scripts, or `pip install ovito`)

### Step 1: Run the full pipeline

```
python tmp_lammps_run.py
```

This builds the TMP, writes `tmp.data` and `in.tmp_compress`, runs the compression in LAMMPS and writes `tmp_compression.csv`. It prints the model size and the largest differences from theory.

Then make the energy table, the OVITO meshes and the figures (needs pandas and matplotlib):

```
python tmp_postprocess.py
```

### Step 2 (optional): Run LAMMPS yourself

```
python tmp_lammps_run.py --write-only
lmp -in in.tmp_compress
```

### Change the design

Edit the parameter block at the top of `tmp_lammps_run.py`:

```
L_, M_, D_, ALPHA = 30.0, 30.0, 30.0, 45.0     # cell size and sub-crease angle
THM0 = 90.0 - 44.4                              # start state
THM_END = 90.0 - 76.2                           # end state
NROWS = 6                                       # 2 rows per unit cell
K_BAR, K_FOLD, K_BEND = 1.0e4, 1.0, 100.0       # stiffnesses
NSTEP = 40                                      # displacement steps
```

### Step 3: Visualize in OVITO

**Solid panels (recommended):**
1. Keep the `tmp_mesh_vtk` folder (or `tmp_mesh_vtk.zip`) in your Downloads folder; set `SEARCH` at the top of the script if it is elsewhere.
2. In OVITO Pro: `File > Run Python Script` and choose `view_tmp_ovito.py`, or `view_tmp_energy_ovito.py` for the crease-energy colours.
3. Press **Zoom all**, then **Play**: the 41 frames show the column from 0 to 66.6 % strain.
4. `view_tmp_energy_ovito.py` reads `tmp_crease_energy.csv` if it finds one under the search folder (your own run); otherwise it uses the built-in values of the default run.
5. In `view_tmp_energy_ovito.py`, set `SCALE = "frame"` to stretch the colours over each frame's own range (fine differences) or `SCALE = "global"` to show the energy building up. Colour ranges appear under **Global Attributes**.

**Wireframe (bars and vertices):**
1. `File > Load File` and choose `tmp.data` (atom style molecular).
2. `Add modification > Load trajectory` and choose `tmp_dump.lammpstrj`.
3. Set the particle radius to about 1.5, the bond width to about 1.0, and switch off the simulation cell.

---

## What to Look for in Results

### Rigid Folding

The width and breadth follow the published TMP formulas throughout (largest differences 0.17 mm and 0.14 mm). The panels stay flat; the creases do all the work.

### Force–Strain Response

The force rises steadily and bends over as the creases close: 26.9 at 16.7 % strain, 43.9 at 33.3 %, 68.1 at 66.6 % (crease-stiffness units). Simulation and theory agree to within 1.0 % at every step.

### Shape Change

Under 66.6 % axial strain the width shrinks by 16.9 % while the breadth grows by 15.4 %. The cross-section alternates from level to level: the front sheet is wide where the rear sheet is narrow, and the other way round.

### Where the Energy Goes

Crease folding stores 99.6 % of the energy; panel bending and bar stretching store the remaining 0.4 %. At full compression the crease energy per vertex ranges from 9 to 111 units. It is highest at the inner corners of the rear sheet's central panels in the lowest and top cells, and lowest at the top and bottom rims.

### Validation Against Experiment

At the half main-fold angles measured on the paper bellows of Yasuda et al. (2013), the model gives sub-crease half-fold angles of 54.17° (measured 54.2°) and 80.15° (measured 80.2°).

### Validation Case: Miura-ori Sheet

`origami_lammps.py` contains the same bar-and-hinge method for a 3 × 3 Miura-ori sheet. Compressed in-plane to 30 %, it follows the exact Miura folding path (Schenk & Guest, 2013) to within 7 × 10⁻⁴ in lateral strain and 3 × 10⁻³ mm in height, and shows the negative in-plane Poisson's ratio.

---

## Common Errors and Fixes

| Error or symptom                                     | Cause                                                       | Fix                                                                     |
| ---------------------------------------------------- | ----------------------------------------------------------- | ----------------------------------------------------------------------- |
| `OSError: libmpi.so.12: cannot open shared object file` | pip LAMMPS built with MPI, MPI not found                 | `pip install mpich`; the script preloads `libmpi.so.12` if it is present |
| `ERROR: Must define bond_style before Bond Coeffs`   | `read_data` placed before the style commands                | Define `bond_style` and `dihedral_style` before `read_data`             |
| `Unrecognized dihedral style 'quadratic'`           | LAMMPS built without EXTRA-MOLECULE                          | Rebuild with `-D PKG_EXTRA-MOLECULE=on`                                 |
| Non-zero starting energy                            | Rest angles in the wrong sign convention                    | Use `lammps_dihedral()` from the script (LAMMPS convention)             |
| OVITO: "no files in the directory matching the filename pattern" | Mesh files not in the folder the script looks in | Use the current `view_*.py` scripts, which search Downloads and unzip `tmp_mesh_vtk.zip` |
| OVITO: "Could not auto-detect the format of the file view_tmp_ovito.py" | Script opened as data              | Use `File > Run Python Script`, not `Load File` or drag-and-drop        |
| OVITO shows only points and thin dashed lines       | Default radius and bond width are tiny for mm units         | Particle radius ≈ 1.5, bond width ≈ 1.0, hide the simulation cell       |
| Panels look plain lavender in OVITO                 | OVITO ignores colours stored in VTK files                    | Use `view_tmp_energy_ovito.py`, which sets the colours itself           |
| `Expected N x 4 array of vertex RGBA colors`        | Old colouring code passed RGB                                | Use the current script (RGBA)                                           |
| `Could not initialize the Vulkan graphics backend`  | Rendering on a machine without a graphics driver             | Render on a desktop, or install `mesa-vulkan-drivers`                   |
| Sheets cross each other or the column is open at the sides | Old version without bonding plates                    | Use the current `tmp_lammps_run.py` (212 bonds, 220 dihedrals in `tmp.data`) |

---

## Limitations

- **Rigid panels:** panel deformation is not resolved, so there are no stress contours inside panels; crease energy is the stand-in for a stress map. A shell finite-element model is needed for panel stresses.
- **Zero thickness:** panels have no thickness, so thick-panel effects and jamming near the flat state are not captured. Contact is off by default.
- **Bonding plates are idealised:** the glued area is modelled as a rigid rectangle between the two outer creases; real glued overlaps also stiffen the nearby creases.
- **Quasi-static only:** energy minimisation, no inertia, damping or rate effects.
- **Normalised units:** forces and energies scale with the crease stiffness per unit length; set `K_FOLD` to your material's value.
- **Small column:** 3 unit cells; boundary effects at the platens are included.

---

## Extending the Model

| Extension                          | What to change                                                                  |
| ---------------------------------- | ------------------------------------------------------------------------------- |
| Longer column or tessellation      | `NROWS`; tile cells in x and y for a TMP honeycomb                              |
| Design sweep                       | `ALPHA`, `L_`, `M_`, `D_`                                                       |
| Stiffer or softer creases          | `K_FOLD`, `K_BEND`                                                              |
| Full flattening                    | `THM_END` close to 0, with panel contact on (`pair_coeff * * A`)                 |
| Dynamic / impact loading           | Replace `minimize` with `fix nve` + damping; move the platen at a set velocity  |
| Panel deformation                  | Refine each panel into a triangle grid with finite bending stiffness            |
| Imperfections                      | Perturb vertex positions or rest angles before loading                          |

---

## Citation

If you use this code in your research, please cite:

```
@software{mishra_2026_tmp_cg,
  author    = {Mishra, Akshansh},
  title     = {Coarse-Grained Bar-and-Hinge Simulation of a Tachi-Miura
               Polyhedron (TMP) Origami Bellows},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25309071},
  url       = {https://doi.org/10.5281/zenodo.25309071}
}
```

Plain text citation:

> Mishra, A. (2026). *Coarse-Grained Bar-and-Hinge Simulation of a Tachi–Miura Polyhedron (TMP) Origami Bellows* [Computer software]. Zenodo. <https://doi.org/10.5281/zenodo.25309071>

The TMP geometry and the validation data come from:

> H. Yasuda, T. Yein, T. Tachi, K. Miura, M. Taya, "Folding behaviour of Tachi–Miura polyhedron bellows", *Proc. R. Soc. A* 469, 20130351 (2013). doi:10.1098/rspa.2013.0351

> H. Yasuda, J. Yang, "Reentrant origami-based metamaterials with negative Poisson's ratio and bistability", *Phys. Rev. Lett.* 114, 185502 (2015). doi:10.1103/PhysRevLett.114.185502

The bar-and-hinge method follows:

> E. T. Filipov, K. Liu, T. Tachi, M. Schenk, G. H. Paulino, "Bar and hinge models for scalable analysis of origami", *Int. J. Solids Struct.* 124, 26–45 (2017). doi:10.1016/j.ijsolstr.2017.05.028

The Miura-ori validation case uses:

> M. Schenk, S. D. Guest, "Geometry of Miura-folded metamaterials", *Proc. Natl. Acad. Sci. USA* 110, 3276–3281 (2013). doi:10.1073/pnas.1217998110

---

## Author

**Akshansh Mishra**
GitHub: <https://github.com/akshansh11>

---

## License

<a rel="license" href="http://creativecommons.org/licenses/by-nc/4.0/"><img alt="Creative Commons Licence" style="border-width:0" src="https://i.creativecommons.org/l/by-nc/4.0/88x31.png" /></a><br />
This work is licensed under a <a rel="license" href="http://creativecommons.org/licenses/by-nc/4.0/">Creative Commons Attribution-NonCommercial 4.0 International License</a>.

You are free to:

- **Share**: copy and redistribute the material in any medium or format
- **Adapt**: remix, transform, and build upon the material

Under the following terms:

- **Attribution**: You must give appropriate credit to Akshansh Mishra and provide a link to this repository
- **NonCommercial**: You may not use the material for commercial purposes

Copyright 2026 Akshansh Mishra. All rights reserved for commercial use.
