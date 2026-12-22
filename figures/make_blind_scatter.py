"""Draw the mmCSM-PPI blind set as measured against predicted.

The deck shows this before it shows any correlation, so that a reader sees the
data before seeing a number summarising it. Both models are drawn on the same
586 rows demo.ipynb scores, in the same colours Part 1 uses.

    python figures/make_blind_scatter.py            # writes figures/blind_scatter.png
"""
import pathlib
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
MM = HERE.parent / "mmcsm-ppi"

blind = pd.read_csv(MM / "data/release/blindtest.csv")
mine = pd.read_csv(MM / "data/predictions_boltz_block_ridge_cohort1237.csv")
# Same set-valued key demo.ipynb uses: the released files do not agree on ordering.
key = lambda p, m: (str(p).upper()[:4], frozenset(str(m).upper().split(",")))
blind["key"] = [key(p, m) for p, m in zip(blind.pdb_file, blind.mutations)]
mine["key"] = [key(p, m) for p, m in zip(mine.pdb, mine.mutations)]
j = blind.merge(mine[["key", "prediction"]], on="key", how="inner")
assert len(j) == 586, len(j)

x, ours, mm = j.experimental_ddg.values, j.prediction.values, j["mmCSM-PPI"].values
OURS, OTHER, INK, SUBTLE = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 260, "figure.facecolor": "white",
    "axes.edgecolor": "#c8c8c8", "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": SUBTLE, "ytick.color": SUBTLE, "grid.color": "#e6e6e6",
    "grid.linewidth": 0.8, "legend.frameon": False, "legend.fontsize": 11,
    "font.size": 10.5})

lim = (-12.2, 9.6)
fig, ax = plt.subplots(figsize=(5.0, 4.4))
ax.plot(lim, lim, color="#b4b4b4", lw=1.2, ls="--", zorder=1)
ax.scatter(x, mm, s=24, color=OTHER, alpha=0.55, linewidths=0.4,
           edgecolors="white", label="mmCSM-PPI", zorder=2)
ax.scatter(x, ours, s=24, color=OURS, alpha=0.65, linewidths=0.4,
           edgecolors="white", label="Block Ridge (ours)", zorder=3)
ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal")
ax.set_xlabel("measured ΔΔG  (kcal/mol)")
ax.set_ylabel("predicted ΔΔG  (kcal/mol)")
ax.grid(True); ax.set_axisbelow(True)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
ax.legend(loc="upper left", handletextpad=0.3, borderaxespad=0.2)
ax.text(0.98, 0.03, "dashed line: perfect prediction", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=9.5, color=SUBTLE)
fig.tight_layout()
out = HERE / "blind_scatter.png"
fig.savefig(out, bbox_inches="tight", facecolor="white")
print(f"wrote {out}")
for name, v in (("measured", x), ("ours", ours), ("mmCSM-PPI", mm)):
    print(f"  {name:10s} sd {v.std(ddof=1):.2f} kcal/mol   range {v.min():+.2f} .. {v.max():+.2f}")
