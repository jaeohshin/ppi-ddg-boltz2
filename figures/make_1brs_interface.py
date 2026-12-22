# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "pymol-open-source-whl",
#     "pillow",
# ]
# ///
"""Render the barnase-barstar interface (PDB 1BRS) for the panel deck's page 2.

The point of that page is that DDG is one number attached to one residue of a
real complex, so the residue it is attached to has to be the thing you see.
Barstar Asp39 sits against barnase's active site.  SKEMPI records two
independent measurements of Asp39->Ala, 7.650 and 5.934 kcal/mol; their mean,
+6.7922, is the label our test set carries for that mutation, and 1BRS is one
of the 116 complexes scored per-structure in demo.ipynb (Pearson r = 0.827
over its 75 variants, holdoutprot split).

Chains A (barnase) and D (barstar) are the pair SKEMPI names in 1BRS_A_D; the
crystal holds three copies of the complex.

Run with:  uv run figures/make_1brs_interface.py
Writes:    figures/1brs_interface.png   -- transparent background, 16:9
           figures/1brs_interface.pse   -- open in PyMOL to rotate it yourself

Rendered with PyMOL (open source).  See .licenses/pymol_LICENSE.txt.
"""

import os
import pathlib
import urllib.request

os.environ["PYOPENGL_PLATFORM"] = "osmesa"

HERE = pathlib.Path(__file__).resolve().parent
PDB = HERE / "_pdb" / "1brs.pdb"
PNG = HERE / "1brs_interface.png"
PSE = HERE / "1brs_interface.pse"

# The two chains wear the deck's own slate and teal, so the figure does not
# introduce a third colour scheme.  Asp39 is the only warm thing on the slide.
BARNASE = "0x5b7fa6"
BARSTAR = "0x6cae9d"
PARTNER = "0x8d99a8"   # the three barnase side chains Asp39 is buried against
HOTSPOT = "0xe0431f"   # barstar Asp39

if not PDB.exists():
    PDB.parent.mkdir(parents=True, exist_ok=True)
    urllib.request.urlretrieve("https://files.rcsb.org/download/1BRS.pdb", PDB)

import pymol  # noqa: E402  pytype: disable=import-error

pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()
from pymol import cmd  # noqa: E402  pytype: disable=import-error

cmd.load(str(PDB), "complex")
if cmd.count_atoms("all") == 0:
    raise SystemExit("ERROR: 1BRS failed to load")

cmd.remove("not chain A+D")        # SKEMPI's 1BRS_A_D; copies B/E and C/F go
cmd.remove("solvent or not alt ''+A")
cmd.alter("all", "alt=''")
cmd.dss()                          # 1BRS carries no secondary-structure records
                                   # for chain D: without this barstar renders
                                   # as one long loop
print("atoms kept:", cmd.count_atoms("all"))

cmd.hide("everything")
cmd.show("cartoon")
cmd.color(BARNASE, "chain A")
cmd.color(BARSTAR, "chain D")

# Asp39 and the three barnase side chains it packs against: Arg83 at 2.50 A,
# His102 at 2.81 A, Arg87 at 2.93 A, measured from this file.
cmd.select("hot", "chain D and resi 39 and not (name C+N+O)")
cmd.select("partners", "chain A and resi 83+87+102 and not (name C+N+O)")
assert cmd.count_atoms("hot") == 5 and cmd.count_atoms("partners") == 23
cmd.show("sticks", "partners")
cmd.color(PARTNER, "partners")
cmd.set("stick_radius", 0.22, "partners")
# Spheres, not sticks: the hot spot has to survive projection onto a screen at
# the back of a room.
cmd.show("spheres", "hot")
cmd.color(HOTSPOT, "hot")
cmd.set("sphere_scale", 0.75, "hot")

cmd.set("cartoon_transparency", 0.10, "chain A")
cmd.set("cartoon_fancy_helices", 1)
cmd.set("ray_shadows", 0)
cmd.set("ray_opaque_background", 0)
cmd.set("antialias", 2)
cmd.set("ambient", 0.22)
cmd.set("specular", 0.18)
cmd.set("depth_cue", 0)
cmd.set("ray_interior_color", "grey80")

cmd.orient("chain A or chain D")
cmd.zoom("chain A or chain D", 1.2)
cmd.png(str(PNG), width=2400, height=1350, dpi=300, ray=1)
cmd.save(str(PSE))
cmd.quit()

# Trim the transparent margin PyMOL leaves, then re-centre on a 16:9 canvas, so
# the complex fills the slide's picture box instead of floating in it.
from PIL import Image  # noqa: E402

im = Image.open(PNG).convert("RGBA")
im = im.crop(im.getchannel("A").getbbox())
margin = 0.03
w, h = int(im.width / (1 - 2 * margin)), int(im.height / (1 - 2 * margin))
if w * 9 / 16 >= h:
    canvas = Image.new("RGBA", (w, int(round(w * 9 / 16))), (255, 255, 255, 0))
else:
    canvas = Image.new("RGBA", (int(round(h * 16 / 9)), h), (255, 255, 255, 0))
canvas.paste(im, ((canvas.width - im.width) // 2, (canvas.height - im.height) // 2), im)
canvas.save(PNG)
print("wrote %s  %dx%d" % (PNG, canvas.width, canvas.height))
