"""Figure 3 -- which of the 295,040 features carry the signal.

(a) each block subset refitted from scratch, with its own penalty curve, under
    each split; the bar is the best score on that arm's own curve.
(b) the paired difference between the 128-wide arm and the full feature set, on
    identical rows and folds.

Numbers: block_ablation.json (a) and pairblock_bootstrap.json (b). Both arms in
(b) are scored on the same 13-point penalty grid, so the difference is
like-for-like.
"""
import sys, pathlib, json
sys.path.insert(0, str(pathlib.Path(__file__).parent))

import numpy as np
import matplotlib.pyplot as plt
from figstyle import fit_width, OURS, INK, SUBTLE, MUTED, COL2, despine, panel_tag

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = pathlib.Path(__file__).parent / "figures" / "fig3_blocks.pdf"

RAMP = {"rdenet": "#9ECAE1", "hom99": "#4292C6", "holdoutprot": "#08519C"}
SPLITS = ["rdenet", "hom99", "holdoutprot"]
ARMS = [("all",  "all",            "295,040"),
        ("wz",   "$w_z$",          "128"),
        ("seq",  "$w_{si}\!+\!w_s$", "294,912"),
        ("ws",   "$w_s$",          "147,456"),
        ("wsi",  "$w_{si}$",       "147,456")]

ba = json.load(open(ROOT / "block_ablation.json"))
pb = json.load(open(ROOT / "pairblock_bootstrap.json"))


def best(split, arm):
    return max(ba[split]["arms"][arm]["curve"],
               key=lambda p: p["per_structure_pcc"])["per_structure_pcc"]


fig, (axA, axB) = plt.subplots(1, 2, figsize=(COL2, 3.05),
                               gridspec_kw={"width_ratios": [1.95, 1.0], "wspace": 0.30})

# ------------------------------------------------------------------ (a) the five arms --
x = np.arange(len(ARMS))
w = 0.26
for k, sp in enumerate(SPLITS):
    vals = [best(sp, a) for a, _, _ in ARMS]
    off = (k - 1) * w
    axA.bar(x + off, vals, width=w - 0.035, color=RAMP[sp], linewidth=0,
            label=sp, zorder=3)

axA.set_xticks(x, [f"{n}\n{wd}" for _, n, wd in ARMS], fontsize=9.2)
axA.set_ylim(0, 0.70)
axA.set_yticks([0, 0.2, 0.4, 0.6])
axA.set_ylabel("per-structure PCC")
axA.yaxis.grid(True); axA.set_axisbelow(True)
despine(axA)
axA.tick_params(bottom=False)
axA.legend(loc="upper right", bbox_to_anchor=(1.01, 1.21), ncol=3, fontsize=9.3,
           handlelength=1.1, handletextpad=0.4, columnspacing=1.0)

# the 128-wide arm is the point of the panel
axA.axvspan(x[1] - 0.46, x[1] + 0.46, color="#FFF4E8", zorder=0)
axA.text(x[1], 0.655, "128 features", ha="center", va="center", fontsize=9.4,
         color=OURS, fontweight="bold")
panel_tag(axA, "a", dx=-0.105, dy=1.24)

# ------------------------------------------------------------------ (b) wz minus all ---
ys = np.arange(len(SPLITS))[::-1]
for y, sp in zip(ys, SPLITS):
    b = pb[sp]["boot"]
    clears = b["hi"] < 0 or b["lo"] > 0
    col = "#D55E00" if clears else MUTED
    axB.plot([b["lo"], b["hi"]], [y, y], color=col, lw=2.6, zorder=3)
    axB.plot([b["delta"]], [y], "o", ms=9, color=col, mec="white", mew=1.4, zorder=4)
    axB.text(b["delta"], y + 0.30, f"{b['delta']:+.3f}", ha="center", va="bottom",
             fontsize=9.8, color=INK, fontweight="bold" if clears else "normal")
    if not clears:
        axB.text(b["hi"] + 0.005, y, "n.s.", ha="left", va="center",
                 fontsize=8.8, color=SUBTLE)

axB.axvline(0, color="#8C8C8C", lw=1.2, zorder=1)
axB.set_yticks(ys, SPLITS, fontsize=9.8)
axB.set_ylim(-0.62, len(SPLITS) - 0.38)
axB.set_xlim(-0.098, 0.062)
axB.set_xticks([-0.08, -0.04, 0, 0.04])
axB.tick_params(axis="x", labelsize=9.3)
axB.set_xlabel("$w_z$ only $-$ all three")
axB.xaxis.grid(True); axB.set_axisbelow(True)
axB.tick_params(left=False)
despine(axB, keep=("bottom",))
axB.text(0.42, 1.21, "dropping 294,912 features", transform=axB.transAxes,
         ha="center", va="center", fontsize=9.4, color=SUBTLE)
panel_tag(axB, "b", dx=-0.33, dy=1.24)

print('final width', round(fit_width(fig, OUT), 3), 'in')
print("wrote", OUT)
