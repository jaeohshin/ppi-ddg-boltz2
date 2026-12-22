"""Figure 4 -- the external benchmark, and what survives a similarity-controlled split.

(a) the ridge's predictions against the measured values on the mmCSM-PPI blind set.
(b) the same comparison as the evaluation is tightened. The top four rows are
    subsets of one fit; the bottom row is a separate leave-one-family-out refit
    and is drawn below a rule to say so.

Everything is recomputed here from the shipped files; nothing is transcribed.
"""
import sys, pathlib, json
sys.path.insert(0, str(pathlib.Path(__file__).parent))

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from figstyle import fit_width, OURS, HEAD, INK, SUBTLE, COL2, despine, panel_tag

ROOT = pathlib.Path(__file__).resolve().parent.parent
MM = ROOT / "mmcsm-ppi" / "data"
OUT = pathlib.Path(__file__).parent / "figures" / "fig4_external.pdf"

# ------------------------------------------------------------------ data ---------------
pred = pd.read_csv(MM / "predictions_boltz_block_ridge_cohort1237.csv")
rel = pd.read_csv(MM / "release" / "blindtest.csv")
pred["k"] = pred.pdb.str.lower() + "|" + pred.mutations
rel["k"] = rel.pdb_file.str.lower().str.replace(".pdb", "", regex=False) + "|" + rel.mutations
J = rel.merge(pred[["k", "prediction"]], on="k")
J["pdb"] = J.pdb_file.str.lower().str.replace(".pdb", "", regex=False)
Y = J.experimental_ddg.values

fam = json.load(open(MM / "families_0.99.json"))
NEWFAM = {p.lower() for p in fam["blind_new_family_pdbs"]}
TRAINED = set()
for line in open(MM / "blind_complexes.txt"):
    p = line.strip().split()
    if p and not p[0].startswith(("#", "[")) and len(p) > 1 and p[1] == "*":
        TRAINED.add(p[0].lower())

LOFO = json.load(open(MM / "family_split" / "RESULTS.json"))


def r_of(sub, col):
    return stats.pearsonr(sub[col].values, sub.experimental_ddg.values)[0]


ROWS = []   # (label, sub-label, mmCSM r, ridge r)
for lab, sub in [("all blind rows", J),
                 ("same PDB in training", J[J.pdb.isin(TRAINED)]),
                 ("PDB entry new", J[~J.pdb.isin(TRAINED)]),
                 ("family new", J[J.pdb.isin(NEWFAM)])]:
    ROWS.append((lab, f"{len(sub)} mut., {sub.pdb.nunique()} cplx.",
                 r_of(sub, "mmCSM-PPI"), r_of(sub, "prediction")))
ROWS.append(("refit, family-disjoint",
             f"{LOFO['families']} families, {LOFO['rows']} rows",
             LOFO["mmCSM_same_rows"]["pearson"], LOFO["arms"]["A"]["metrics"]["pearson"]))

fig, (axA, axB) = plt.subplots(1, 2, figsize=(COL2, 3.05),
                               gridspec_kw={"width_ratios": [1.0, 1.66], "wspace": 0.72})

# ------------------------------------------------------------------ (a) the scatter ----
r_ridge = stats.pearsonr(J.prediction.values, Y)[0]
rmse = float(np.sqrt(np.mean((J.prediction.values - Y) ** 2)))
lim = (-3.6, 9.6)
axA.plot(lim, lim, color="#C4C4C4", lw=1.0, ls=(0, (4, 3)), zorder=1)
axA.scatter(Y, J.prediction.values, s=10, color=OURS, alpha=0.38, linewidths=0, zorder=3)
axA.set_xlim(*lim); axA.set_ylim(*lim)
axA.set_xticks([-2, 0, 2, 4, 6, 8]); axA.set_yticks([-2, 0, 2, 4, 6, 8])
axA.set_xlabel("measured $\\Delta\\Delta G$ (kcal/mol)")
axA.set_ylabel("predicted (kcal/mol)")
axA.grid(True); axA.set_axisbelow(True)
axA.tick_params(labelsize=9.5)
despine(axA)
axA.text(0.045, 0.96, f"$r$ = {r_ridge:.3f}", transform=axA.transAxes, ha="left",
         va="top", fontsize=11.5, color=OURS, fontweight="bold")
axA.text(0.045, 0.855, f"RMSE {rmse:.2f} kcal/mol", transform=axA.transAxes,
         ha="left", va="top", fontsize=9.0, color=SUBTLE)
panel_tag(axA, "a", dx=-0.36, dy=1.17)

# ------------------------------------------------------------------ (b) the ladder -----
ys = np.arange(len(ROWS))[::-1]
for y, (lab, sub, mm, rg) in zip(ys, ROWS):
    axB.plot([mm, rg], [y, y], color="#D4D4D4", lw=2.4, zorder=2)
    axB.plot([mm], [y], "o", ms=8.5, color=HEAD, mec="white", mew=1.3, zorder=3)
    axB.plot([rg], [y], "o", ms=8.5, color=OURS, mec="white", mew=1.3, zorder=3)
    lo_v, hi_v = (mm, rg) if mm < rg else (rg, mm)
    lo_c, hi_c = (HEAD, OURS) if mm < rg else (OURS, HEAD)
    axB.text(lo_v - 0.030, y, f"{lo_v:.2f}", ha="right", va="center",
             fontsize=9.4, color=lo_c, fontweight="bold" if lo_c is OURS else "normal")
    axB.text(hi_v + 0.030, y, f"{hi_v:.2f}", ha="left", va="center",
             fontsize=9.4, color=hi_c, fontweight="bold" if hi_c is OURS else "normal")

axB.axvline(0, color="#B4B4B4", lw=1.0, zorder=1)
axB.axhline(0.5, color="#BEBEBE", lw=1.0, ls=(0, (3, 3)), zorder=1)
axB.set_yticks(ys, [f"{lab}\n{sub}" for lab, sub, _, _ in ROWS], fontsize=9.0)
axB.set_ylim(-0.66, len(ROWS) - 0.34)
axB.set_xlim(-0.30, 1.13)
axB.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
axB.set_xlabel("Pearson $r$ against measured $\\Delta\\Delta G$")
axB.xaxis.grid(True); axB.set_axisbelow(True)
axB.tick_params(left=False, labelsize=9.5)
despine(axB, keep=("bottom",))
axB.plot([], [], "o", ms=8, color=OURS, label="block ridge")
axB.plot([], [], "o", ms=8, color=HEAD, label="mmCSM-PPI")
axB.legend(loc="lower left", bbox_to_anchor=(-0.01, 0.995), ncol=2, fontsize=9.4,
           handletextpad=0.35, columnspacing=1.4)
panel_tag(axB, "b", dx=-0.56, dy=1.17)

print('final width', round(fit_width(fig, OUT), 3), 'in')
print("wrote", OUT, f"| r={r_ridge:.4f} rmse={rmse:.3f}")
