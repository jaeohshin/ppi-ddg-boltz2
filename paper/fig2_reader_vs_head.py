"""Figure 2 -- a closed-form ridge against the trained head, under three splits.

(a) per-structure PCC of each model, at the penalty each split's selection rule
    returned.
(b) the paired difference across the whole penalty grid, so the comparison does
    not rest on one selected penalty.

Every number is read from docs/comparison_{split}.json, which compare.py writes.
"""
import sys, pathlib, json
sys.path.insert(0, str(pathlib.Path(__file__).parent))

import numpy as np
import matplotlib.pyplot as plt
from figstyle import fit_width, OURS, HEAD, INK, SUBTLE, MUTED, COL2, despine, panel_tag

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = pathlib.Path(__file__).parent / "figures" / "fig2_reader_vs_head.pdf"

# the penalty each split's rule returned; see docs/SELECTION.md for rdenet
PINNED = {"rdenet": 31.6227766016838, "hom99": 31.6227766016838, "holdoutprot": 10.0}
LABEL = {"rdenet":      ("rdenet",      "by PDB entry",       "56%"),
         "hom99":       ("hom99",       "99% identity",       "none"),
         "holdoutprot": ("holdoutprot", "curators' groups",   "0%")}
# a sequential blue: light = most leakage, dark = none. The hue is the ridge's.
RAMP = {"rdenet": "#9ECAE1", "hom99": "#4292C6", "holdoutprot": "#08519C"}

CMP = {s: json.load(open(ROOT / f"docs/comparison_{s}.json")) for s in PINNED}
ORDER = ["rdenet", "hom99", "holdoutprot"]

fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.0, 2.95),
                               gridspec_kw={"width_ratios": [1.22, 0.88], "wspace": 0.80})

# ------------------------------------------------------------------ (a) where each lands
rows = []
for s in ORDER:
    pt = min(CMP[s]["penalty_curve"], key=lambda p: abs(p["alpha"] - PINNED[s]))
    rows.append((s, CMP[s]["head_ensemble"]["per_structure_pcc"],
                 pt["reader_per_structure_pcc"]))

ys = np.arange(len(rows))[::-1]
for y, (s, head, reader) in zip(ys, rows):
    axA.plot([head, reader], [y, y], color="#D2D2D2", lw=2.4, zorder=2)
    axA.plot([head], [y], "o", ms=9, color=HEAD, mec="white", mew=1.4, zorder=3)
    axA.plot([reader], [y], "o", ms=9, color=OURS, mec="white", mew=1.4, zorder=3)
    axA.text(head - 0.008, y, f"{head:.3f}", ha="right", va="center",
             fontsize=9.8, color=HEAD)
    axA.text(reader + 0.008, y, f"{reader:.3f}", ha="left", va="center",
             fontsize=9.8, color=OURS, fontweight="bold")

axA.set_yticks(ys, [f"{LABEL[s][0]}\n{LABEL[s][1]}" for s, _, _ in rows], fontsize=10)
axA.set_ylim(-0.62, len(rows) - 0.38)
axA.set_xlim(0.468, 0.648)
axA.set_xticks([0.50, 0.55, 0.60])
axA.tick_params(axis="x", labelsize=9.5)
axA.set_xlabel("per-structure PCC")
axA.xaxis.grid(True); axA.set_axisbelow(True)
axA.tick_params(left=False)
despine(axA, keep=("bottom",))
axA.plot([], [], "o", ms=8, color=OURS, label="block ridge (this work)")
axA.plot([], [], "o", ms=8, color=HEAD, label="trained head, 58.4M param.")
axA.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.33), ncol=1,
           handletextpad=0.35, labelspacing=0.28, fontsize=9.5)
panel_tag(axA, "a", dx=-0.47, dy=1.36)

# external leakage, as a right-hand gutter
gutA = axA.get_yaxis_transform()
axA.text(1.045, ys[0] + 0.66, "external\nleakage", transform=gutA, ha="left",
         va="center", fontsize=8.4, color=SUBTLE, linespacing=1.3)
for y, (s, _, _) in zip(ys, rows):
    axA.text(1.045, y, LABEL[s][2], transform=gutA, ha="left", va="center",
             fontsize=9.0, color=INK if LABEL[s][2] != "0%" else OURS,
             fontweight="bold" if LABEL[s][2] in ("56%", "0%") else "normal",
             linespacing=1.25)

# ------------------------------------------------------------------ (b) the whole grid -
for s in ORDER:
    cur = CMP[s]["penalty_curve"]
    a = np.array([p["alpha"] for p in cur])
    d = np.array([p["delta"] for p in cur])
    ok = np.array([p["interval_excludes_zero"] for p in cur])
    axB.plot(a, d, color=RAMP[s], lw=1.3, alpha=0.55, zorder=2)
    seg = np.where(ok)[0]
    if len(seg):
        axB.plot(a[seg.min():seg.max() + 1], d[seg.min():seg.max() + 1],
                 color=RAMP[s], lw=3.0, zorder=3)
    axB.text(a[-1] * 1.6, d[-1], LABEL[s][0], color=RAMP[s], fontsize=9.6,
             va="center", ha="left", fontweight="bold")

axB.axhline(0, color="#8C8C8C", lw=1.2, zorder=1)
axB.set_xscale("log")
axB.set_xlim(7e-4, 9e3)
axB.set_xticks([1e-3, 1e-1, 1e1, 1e3])
axB.set_ylim(-0.115, 0.125)
axB.set_xlabel("ridge penalty $\\alpha$")
axB.set_ylabel("ridge $-$ head (PCC)")
axB.yaxis.grid(True); axB.set_axisbelow(True)
despine(axB)
axB.text(1.2e-3, 0.112, "thick: 95% interval excludes zero", fontsize=8.8,
         color=SUBTLE, ha="left", va="center")
panel_tag(axB, "b", dx=-0.27, dy=1.36)

print('final width', round(fit_width(fig, OUT), 3), 'in')
print("wrote", OUT)
