"""
view_tmp_ovito.py - load the TMP folding animation (panel meshes) into OVITO Pro.
Run with: OVITO Pro -> File -> Run Python Script...
Finds tmp_mesh.000.vtk ... tmp_mesh.040.vtk anywhere under Downloads,
or unzips tmp_mesh_vtk.zip by itself.
"""
import os, glob, zipfile
from ovito.io import import_file
from ovito import scene

SEARCH = r"C:\Users\pedit\Downloads"      # where the mesh files or the zip are

# 1. find the mesh files (or unzip them)
hits = sorted(glob.glob(os.path.join(SEARCH, "**", "tmp_mesh.000.vtk"), recursive=True),
              key=os.path.getmtime)
if hits:
    folder = os.path.dirname(hits[-1])                      # newest copy
else:
    zips = sorted(glob.glob(os.path.join(SEARCH, "tmp_mesh_vtk*.zip")), key=os.path.getmtime)
    if not zips:
        raise FileNotFoundError("No tmp_mesh.000.vtk or tmp_mesh_vtk.zip found in " + SEARCH)
    folder = os.path.join(SEARCH, "tmp_mesh_vtk_unzipped")
    os.makedirs(folder, exist_ok=True)
    with zipfile.ZipFile(zips[-1]) as z:
        for n in z.namelist():
            if n.endswith(".vtk"):
                with z.open(n) as src, open(os.path.join(folder, os.path.basename(n)), "wb") as dst:
                    dst.write(src.read())
print("using mesh files in:", folder)

# 2. remove the old wireframe and load the 41 mesh files as one animation
for p in list(scene.pipelines):
    p.remove_from_scene()
pipeline = import_file(os.path.join(folder, "tmp_mesh.*.vtk"))
pipeline.add_to_scene()
print("frames loaded:", pipeline.source.num_frames)

# 3. show the crease lines on the panels
for mesh in pipeline.compute(0).triangle_meshes.values():
    mesh.vis.highlight_edges = True
