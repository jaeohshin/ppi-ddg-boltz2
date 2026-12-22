"""Figure 1 -- what the model is.

Drawn, not measured: no number in this figure comes from a fit. The widths
147,456 / 147,456 / 128 are the shapes of the three representation blocks and
are the only quantities shown.

The axes fill the figure exactly, x and y share a scale, and the figure is saved
at its declared size (bbox_inches=None), so one unit is a fixed 4.99 pt and the
box widths below can be checked against the text they have to hold.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent))

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
from figstyle import OURS, HEAD, INK, SUBTLE, COL2

OUT = pathlib.Path(__file__).parent / "figures" / "fig1_method.pdf"

W_IN, H_IN = COL2, 2.60
fig = plt.figure(figsize=(W_IN, H_IN))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100); ax.set_ylim(0, 100 * H_IN / W_IN); ax.axis("off")
ax.set_aspect("equal")

TOP, BOT = 34.0, 10.5         # the band every stage box sits in
MID = (TOP + BOT) / 2


def box(x0, x1, y0=BOT, y1=TOP, *, edge="#B0B0B0", face="white", lw=1.0, r=1.4):
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0,
                                boxstyle=f"round,pad=0,rounding_size={r}",
                                linewidth=lw, edgecolor=edge, facecolor=face, zorder=2))


def arrow(x0, x1, y):
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>", mutation_scale=11,
                                 linewidth=1.4, color="#9A9A9A", zorder=4,
                                 shrinkA=0, shrinkB=0))


def txt(x, y, s, **kw):
    kw.setdefault("ha", "center"); kw.setdefault("va", "center")
    kw.setdefault("fontsize", 10); kw.setdefault("color", INK); kw.setdefault("zorder", 5)
    return ax.text(x, y, s, **kw)


# ---------------------------------------------------------------- 1. the two inputs ----
def complex_glyph(cx, cy, mutated):
    ax.add_patch(Circle((cx - 2.1, cy), 2.7, facecolor="#D6E8F3", edgecolor=OURS,
                        linewidth=1.2, zorder=3))
    ax.add_patch(Circle((cx + 2.1, cy), 2.7, facecolor="#ECECEC", edgecolor="#9A9A9A",
                        linewidth=1.2, zorder=3))
    if mutated:
        ax.plot([cx + 2.0], [cy], marker="*", ms=9, color=HEAD, zorder=6)


complex_glyph(9.0, 27.5, False)
txt(9.0, 32.9, "wild type", fontsize=9.6)
complex_glyph(9.0, 16.0, True)
txt(9.0, 10.8, "mutant", fontsize=9.6)
txt(9.0, 7.2, "one substitution", fontsize=8.8, color=HEAD)
arrow(13.2, 17.9, 27.5)
arrow(13.2, 17.9, 16.0)

# ---------------------------------------------------------------- 2. frozen Boltz-2 ----
box(18.2, 29.2, face="#FAFAFA")
txt(23.7, 29.4, "Boltz-2", fontsize=12, fontweight="bold")
txt(23.7, 25.6, "co-folding", fontsize=9.6, color=SUBTLE)
txt(23.7, 20.4, "frozen", fontsize=11, fontweight="bold", color=HEAD)
txt(23.7, 15.2, "folded\nonce", fontsize=8.8, color=SUBTLE, linespacing=1.4)
arrow(29.5, 32.1, MID)

# ---------------------------------------------------------------- 3. the three blocks --
txt(45.4, 36.6, "mutant $-$ wild type, per block", fontsize=9.4, color=SUBTLE)
for y0, sym, name, width, col in [(27.2, "$w_{si}$", "input single", "147,456", "#9A9A9A"),
                                  (20.2, "$w_{s}$",  "trunk single", "147,456", "#9A9A9A"),
                                  (13.2, "$w_{z}$",  "pair",         "128",     OURS)]:
    strong = col == OURS
    box(32.4, 58.4, y0, y0 + 5.4, edge=col, lw=1.5 if strong else 1.0)
    txt(35.4, y0 + 2.7, sym, fontsize=11, color=col,
        fontweight="bold" if strong else "normal")
    txt(38.8, y0 + 2.7, name, fontsize=9.0, ha="left")
    txt(57.4, y0 + 2.7, width, fontsize=9.0, ha="right", color=col,
        fontweight="bold" if strong else "normal")
arrow(58.7, 61.3, MID)

# ---------------------------------------------------------------- 4. the block kernel --
box(61.6, 74.6, face="#FAFAFA")
txt(68.1, 30.2, "block\nkernel", fontsize=11, fontweight="bold", linespacing=1.3)
txt(68.1, 21.6, r"$K=\sum_b \dfrac{Z_b Z_b^{\!\top}}{p_b}$", fontsize=11.5)
txt(68.1, 14.0, "each block\nstandardised,\nGram $\\div$ width",
    fontsize=7.8, color=SUBTLE, linespacing=1.45)
arrow(74.9, 77.5, MID)

# ---------------------------------------------------------------- 5. the solve ---------
box(77.8, 88.8, edge=OURS, lw=1.6)
txt(83.3, 26.4, "ridge", fontsize=11, fontweight="bold", color=OURS)
txt(83.3, 20.4, "closed\nform", fontsize=9.2, color=OURS, linespacing=1.35)
arrow(89.1, 91.7, MID)
txt(95.3, MID + 1.3, r"$\Delta\Delta G$", fontsize=13.5, fontweight="bold")
txt(95.3, MID - 3.4, "predicted", fontsize=8.8, color=SUBTLE)

# ---------------------------------------------------------------- footer ---------------
ax.plot([2.0, 98.0], [4.6, 4.6], color="#DCDCDC", lw=0.9, zorder=1)
txt(2.0, 2.2,
    "Nothing is trained: the only fitted quantities are a ridge penalty and a block "
    "weight, both chosen inside the training\nfolds. One eigendecomposition serves the "
    "whole penalty grid — no gradient descent, no seed, no GPU.",
    fontsize=8.3, color=SUBTLE, ha="left", linespacing=1.5)

fig.savefig(OUT, bbox_inches=None)
print("wrote", OUT)
