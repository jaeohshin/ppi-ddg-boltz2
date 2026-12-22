#!/usr/bin/env python3
"""Recompute every manuscript number that comes from this repository, and check it.

The manuscript also quotes numbers produced in the working repository
(prefold-dg-mechanism); those cannot be recomputed here and are listed in
NOTES.md section 2 with the commit and artefact that holds each one. Everything
else -- the external benchmark, the selection study, the family-disjoint refit,
the extended penalty grid and every cohort count -- is recomputed below from the
committed files and compared against the value as printed.

Correlations are scored with the repository's own harness (mmcsm_bench.score),
so the intervals here are the intervals the manuscript quotes: a bootstrap over
whole complexes, 4,000 draws, seed 0.

    python paper/verify_numbers.py          # check, print a table, write JSON
    python paper/verify_numbers.py --json   # the JSON only

Exit status is 1 if any value disagrees with the manuscript.
"""
import json
import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "mmcsm-ppi"))
from mmcsm_bench.score import bootstrap_complexes, metrics  # noqa: E402
from scipy import stats  # noqa: E402


def paired_delta(y, a, b, groups, n_boot=10_000, seed=0):
    """Paired difference in Pearson r, resampling whole complexes.

    This is the loop in mmcsm-ppi/analyse_homology.py verbatim -- 10,000 draws,
    seed 0, no early stop -- because that is the script that produced the
    stratified intervals the manuscript prints. mmcsm_bench.score.paired_delta
    takes 4,000 draws, which moves the lower bound of the smallest stratum.
    """
    y, a, b, g = (np.asarray(v, float) if v is not y else np.asarray(v, float)
                  for v in (y, a, b, groups)) if False else (
        np.asarray(y, float), np.asarray(a, float), np.asarray(b, float), np.asarray(groups))
    rng = np.random.default_rng(seed)
    uniq = np.unique(g)
    idx = {q: np.where(g == q)[0] for q in uniq}
    ds = []
    for _ in range(n_boot):
        m = np.concatenate([idx[q] for q in rng.choice(uniq, len(uniq))])
        ra = stats.pearsonr(y[m], a[m])[0]
        rb = stats.pearsonr(y[m], b[m])[0]
        if np.isfinite(ra) and np.isfinite(rb):
            ds.append(ra - rb)
    lo, hi = np.percentile(ds, [2.5, 97.5])
    return {"delta": float(stats.pearsonr(y, a)[0] - stats.pearsonr(y, b)[0]),
            "lo": float(lo), "hi": float(hi), "n_complexes": int(len(uniq)),
            "beats": bool(lo > 0)}

MM = ROOT / "mmcsm-ppi" / "data"
OUT = pathlib.Path(__file__).parent / "verified_numbers.json"

CHECKS, RESULTS = [], {}


def check(name, got, printed, tol, where):
    """Record one comparison. tol is absolute, on the printed precision."""
    ok = got is not None and abs(float(got) - float(printed)) <= tol
    CHECKS.append((name, float(got), float(printed), tol, ok, where))
    return got


# --------------------------------------------------------------- the blind set ---------
rel = pd.read_csv(MM / "release" / "blindtest.csv")
rel["pdb"] = rel.pdb_file.str.lower().str.replace(".pdb", "", regex=False)
rel["k"] = rel.pdb + "|" + rel.mutations


def blind(cohort):
    pr = pd.read_csv(MM / f"predictions_boltz_block_ridge_{cohort}.csv")
    pr["k"] = pr.pdb.str.lower() + "|" + pr.mutations
    return rel.merge(pr[["k", "prediction"]], on="k")


J = blind("cohort1237")                 # the fit the manuscript reports
Y, G = J.experimental_ddg.values, J.pdb.values

check("blind rows", len(J), 586, 0, "Table 3, Fig. 4")
check("blind complexes", J.pdb.nunique(), 66, 0, "Table 3")

# Table 3. Predictions and the released baselines are all in kcal/mol.
TABLE3 = {"Block ridge": ("prediction", 0.865, (0.771, 0.907), 0.813, 1.436, 1.119),
          "mmCSM-PPI":   ("mmCSM-PPI",  0.702, (0.477, 0.816), 0.650, 2.035, 1.489),
          "FoldX":       ("foldx",      0.402, (0.242, 0.528), 0.381, 5.285, 4.138)}
RESULTS["table3"] = {}
for name, (col, r_p, ci_p, rho_p, rmse_p, mae_p) in TABLE3.items():
    m = metrics(Y, J[col].values)
    lo, hi = bootstrap_complexes(Y, J[col].values, G)
    RESULTS["table3"][name] = dict(m, ci=[lo, hi])
    check(f"Table 3 {name} r", m["pearson"], r_p, 5e-4, "Table 3")
    check(f"Table 3 {name} rho", m["spearman"], rho_p, 5e-4, "Table 3")
    check(f"Table 3 {name} RMSE", m["rmse"], rmse_p, 5e-4, "Table 3")
    check(f"Table 3 {name} MAE", m["mae"], mae_p, 5e-4, "Table 3")
    # the interval is a bootstrap: allow one count in the second decimal
    check(f"Table 3 {name} CI lo", lo, ci_p[0], 0.01, "Table 3")
    check(f"Table 3 {name} CI hi", hi, ci_p[1], 0.01, "Table 3")

# --------------------------------------------------- the ladder, graded by training -----
fam = json.load(open(MM / "families_0.99.json"))
NEWFAM = {p.lower() for p in fam["blind_new_family_pdbs"]}
TRAINED = {p[0].lower() for p in (l.split() for l in open(MM / "blind_complexes.txt"))
           if p and not p[0].startswith(("#", "[")) and len(p) > 1 and p[1] == "*"}

STRATA = {"all blind rows":      (J,                       586, 66, 0.163, (0.061, 0.348)),
          "PDB entry in training": (J[J.pdb.isin(TRAINED)], 516, 49, 0.142, (0.039, 0.351)),
          "PDB entry new":       (J[~J.pdb.isin(TRAINED)],   70, 17, 0.082, (-0.024, 0.332)),
          "protein family new":  (J[J.pdb.isin(NEWFAM)],     19,  7, -0.388, (-1.481, -0.005))}
RESULTS["strata"] = {}
for name, (sub, n_p, c_p, d_p, ci_p) in STRATA.items():
    d = paired_delta(sub.experimental_ddg.values, sub.prediction.values,
                     sub["mmCSM-PPI"].values, sub.pdb.values)
    RESULTS["strata"][name] = dict(d, rows=len(sub), complexes=int(sub.pdb.nunique()))
    check(f"{name}: rows", len(sub), n_p, 0, "Results, SI S5")
    check(f"{name}: complexes", sub.pdb.nunique(), c_p, 0, "Results, SI S5")
    check(f"{name}: paired delta", d["delta"], d_p, 5e-4, "Results, SI S5")
    check(f"{name}: delta CI lo", d["lo"], ci_p[0], 0.01, "Results, SI S5")
    check(f"{name}: delta CI hi", d["hi"], ci_p[1], 0.01, "Results, SI S5")

assert set(STRATA["PDB entry new"][0].pdb) >= NEWFAM, "family-new is not inside PDB-new"
check("516 + 70 == 586", len(J[J.pdb.isin(TRAINED)]) + len(J[~J.pdb.isin(TRAINED)]),
      len(J), 0, "Results")

# ------------------------------------------- the family-new stratum, and dropping 1XXM --
ident = {r["pdb"].lower(): r for r in
         json.load(open(MM / "identity_to_training.json"))["results"]}
newfam_id = {p: ident[p]["max_identity"] for p in sorted(NEWFAM) if p in ident}
RESULTS["family_new_identity"] = newfam_id
below = [v for v in newfam_id.values() if v < 0.9]
check("family-new complexes below 90% identity", len(below), 6, 0, "SI S5")
check("lowest identity in that stratum", min(below), 0.316, 5e-4, "SI S5")
check("highest identity in that stratum", max(below), 0.359, 5e-4, "SI S5")
check("1XXM identity to 1JTG", newfam_id["1xxm"], 0.989, 5e-4, "SI S5")

sub = J[J.pdb.isin(NEWFAM - {"1xxm"})]
d = paired_delta(sub.experimental_ddg.values, sub.prediction.values,
                 sub["mmCSM-PPI"].values, sub.pdb.values)
RESULTS["family_new_without_1xxm"] = dict(d, rows=len(sub))
check("family-new without 1XXM: rows", len(sub), 18, 0, "SI S5")
check("family-new without 1XXM: complexes", sub.pdb.nunique(), 6, 0, "SI S5")
check("family-new without 1XXM: delta", d["delta"], -0.193, 5e-4, "SI S5")
check("family-new without 1XXM: CI lo", d["lo"], -1.532, 0.01, "SI S5")
check("family-new without 1XXM: CI hi", d["hi"], 0.048, 0.01, "SI S5")

# ------------------------------------------------------- SI S3, the selection study -----
SEL = [("single 3-fold, by PDB (1,231 rows)", "cohort1231", 0.8146, 0.8683, 1.408),
       ("single 3-fold, by PDB (1,237 rows)", "cohort1237", 0.8128, 0.8648, 1.436)]
RESULTS["selection"] = {}
for name, cohort, rho_p, r_p, rmse_p in SEL:
    m = metrics(rel.merge(blind(cohort)[["k", "prediction"]], on="k").experimental_ddg.values,
                blind(cohort).prediction.values)
    RESULTS["selection"][name] = m
    check(f"SI S3 {name}: rho", m["spearman"], rho_p, 5e-4, "SI S3")
    check(f"SI S3 {name}: r", m["pearson"], r_p, 5e-4, "SI S3")
    check(f"SI S3 {name}: RMSE", m["rmse"], rmse_p, 5e-4, "SI S3")

for name, f, rho_p, r_p, rmse_p in [
        ("10x3 repeats, by PDB", "repeated_RESULTS.json", 0.8014, 0.8565, 1.482),
        ("10x3 repeats, row-level", "matched_RESULTS.json", 0.8213, 0.8424, 1.618),
        ("30 Monte-Carlo, mixture-matched", "mixture_RESULTS.json", 0.8301, 0.8573, 1.507)]:
    d = json.load(open(MM / "selection_study" / f))["ridge"]
    RESULTS["selection"][name] = d
    check(f"SI S3 {name}: rho", d["spearman"], rho_p, 5e-4, "SI S3")
    check(f"SI S3 {name}: r", d["pearson"], r_p, 5e-4, "SI S3")
    check(f"SI S3 {name}: RMSE", d["rmse"], rmse_p, 5e-4, "SI S3")

# the six-row decomposition the section turns on
r1231 = metrics(Y, blind("cohort1231").prediction.values)["pearson"]
ps = json.load(open(MM / "penalty_sensitivity.json"))
at = {k: [r for r in v if abs(r["w"] - 0.5) < 1e-9 and abs(r["alpha"] - 1.0) < 1e-9][0]
      for k, v in ps.items()}
r1237_same = max(at.values(), key=lambda r: r["pearson"])["pearson"]
RESULTS["six_rows"] = {"1231 at its own argmax": r1231,
                       "1237 at (w=0.5, alpha=1)": r1237_same,
                       "1237 at its own argmax": metrics(Y, J.prediction.values)["pearson"]}
check("SI S3 start of the decomposition", r1231, 0.8683, 5e-4, "SI S3")
check("SI S3 data effect at fixed penalty", r1237_same - r1231, 0.0014, 5e-4, "SI S3")
check("SI S3 argmax effect",
      metrics(Y, J.prediction.values)["pearson"] - r1237_same, -0.0049, 5e-4, "SI S3")

# -------------------------------------------------- SI S5, the family-disjoint refit ----
L = json.load(open(MM / "family_split" / "RESULTS.json"))
RESULTS["lofo"] = L["arms"] | {"mmCSM": L["mmCSM_same_rows"]}
check("SI S5 families", L["families"], 34, 0, "SI S5")
check("SI S5 rows", L["rows"], 586, 0, "SI S5")
for arm, r_p, rho_p, rmse_p, mae_p in [("mmCSM", 0.702, 0.650, 2.035, 1.489),
                                       ("A", 0.555, 0.620, 2.380, 1.800),
                                       ("B", 0.403, 0.405, 2.934, 2.134),
                                       ("C", 0.451, 0.460, 2.695, 1.982)]:
    m = L["mmCSM_same_rows"] if arm == "mmCSM" else L["arms"][arm]["metrics"]
    check(f"SI S5 {arm}: r", m["pearson"], r_p, 5e-4, "SI S5")
    check(f"SI S5 {arm}: rho", m["spearman"], rho_p, 5e-4, "SI S5")
    check(f"SI S5 {arm}: RMSE", m["rmse"], rmse_p, 5e-4, "SI S5")
    check(f"SI S5 {arm}: MAE", m["mae"], mae_p, 5e-4, "SI S5")

# --------------------------------------------------- SI S4, the extended penalty grid ---
pb = json.load(open(ROOT / "pair_block_scores.json"))
RESULTS["extended_grid"] = {s: dict(pb[s]["best"], interior=pb[s]["argmax_interior"])
                            for s in pb}
for split, a_p, pcc_p in [("rdenet", 56, 0.5890), ("hom99", 100, 0.5784),
                          ("holdoutprot", 562, 0.5759), ("ppiformer", 100, 0.5731)]:
    b = pb[split]["best"]
    check(f"SI S4 {split}: selected alpha", b["alpha"], a_p, 0.5, "SI S4")
    check(f"SI S4 {split}: wz score", b["per_structure_pcc"], pcc_p, 5e-4, "SI S4")
    assert pb[split]["argmax_interior"], f"{split}: argmax at the grid edge"
    check(f"SI S4 {split}: variants", pb[split]["n_variants"], 5731, 0, "Methods")
    check(f"SI S4 {split}: complexes", pb[split]["n_structures"], 333, 0, "Methods")

# ------------------------------------------- Table 1, the ridge against the head -------
TAB1 = {"rdenet":      (0.589, 0.626, 0.603, 31.622776601683796, 0.014, (-0.024, 0.054), 0),
        "hom99":       (0.505, 0.573, None, None,                0.068, (0.029, 0.109), 7),
        "holdoutprot": (0.524, 0.579, None, None,                0.055, (0.021, 0.088), 7)}
RESULTS["table1"] = {}
for split, (head_p, hi_p, lo_p, lo_alpha, d_p, ci_p, clear_p) in TAB1.items():
    c = json.load(open(ROOT / "docs" / f"comparison_{split}.json"))
    RESULTS["table1"][split] = {"head_ensemble": c["head_ensemble"]["per_structure_pcc"],
                                "best_reader": c["best_reader"],
                                "clear": c["n_penalties_with_interval_excluding_zero"]}
    check(f"Table 1 {split}: head (3-seed ensemble)",
          c["head_ensemble"]["per_structure_pcc"], head_p, 1e-3, "Table 1")
    check(f"Table 1 {split}: ridge, best penalty",
          c["best_reader"]["reader_per_structure_pcc"], hi_p, 1e-3, "Table 1")
    check(f"Table 1 {split}: clear of 13",
          c["n_penalties_with_interval_excluding_zero"], clear_p, 0, "Table 1, Fig. 2b")
    check(f"Table 1 {split}: variants", c["n_variants"], 5731, 0, "Methods")
    check(f"Table 1 {split}: complexes scored", c["n_complexes_scored"], 116, 0, "Methods")
    # the quoted difference: rdenet is quoted at the low end of its range, the others at
    # the penalty their rule returned
    row = (c["best_reader"] if lo_alpha is None else
           next(r for r in c["penalty_curve"] if abs(r["alpha"] - lo_alpha) < 1e-9))
    check(f"Table 1 {split}: difference", row["delta"], d_p, 1e-3, "Table 1")
    check(f"Table 1 {split}: difference CI lo", row["ci95"][0], ci_p[0], 1e-3, "Table 1")
    check(f"Table 1 {split}: difference CI hi", row["ci95"][1], ci_p[1], 1e-3, "Table 1")
    if lo_p is not None:
        check(f"Table 1 {split}: low end of the range",
              row["reader_per_structure_pcc"], lo_p, 1e-3, "Table 1, SI S3")

# ------------------------------------------------ Table 2, which blocks carry it -------
BA = json.load(open(ROOT / "block_ablation.json"))


def arm_best(split, arm):
    return max(BA[split]["arms"][arm]["curve"],
               key=lambda r: r["per_structure_pcc"])["per_structure_pcc"]


TAB2 = {"all": (0.626, 0.573, 0.579), "wz": (0.588, 0.578, 0.575),
        "seq": (0.560, 0.452, 0.491), "ws": (0.558, 0.450, 0.488),
        "wsi": (0.326, 0.299, 0.306)}
RESULTS["table2"] = {}
for arm, printed in TAB2.items():
    RESULTS["table2"][arm] = {}
    for split, v in zip(("rdenet", "hom99", "holdoutprot"), printed):
        got = arm_best(split, arm)
        RESULTS["table2"][arm][split] = got
        check(f"Table 2 {arm} on {split}", got, v, 1e-3, "Table 2, Fig. 3a")

# the Results sentence about the two sequence blocks
inc = [arm_best(s, "seq") - arm_best(s, "ws") for s in ("rdenet", "hom99", "holdoutprot")]
RESULTS["wsi_increment"] = dict(zip(("rdenet", "hom99", "holdoutprot"), inc))
check("largest gain from adding w_si to w_s", max(inc), 0.003, 5e-4, "Results")
check("w_si alone, lowest", min(arm_best(s, "wsi") for s in TAB1), 0.30, 5e-3, "Results")
check("w_si alone, highest", max(arm_best(s, "wsi") for s in TAB1), 0.33, 5e-3, "Results")
check("w_s alone, lowest", min(arm_best(s, "ws") for s in TAB1), 0.45, 5e-3, "Results")
check("w_s alone, highest", max(arm_best(s, "ws") for s in TAB1), 0.56, 5e-3, "Results")

# the paired wz-minus-all difference, abstract and Results
PB = json.load(open(ROOT / "pairblock_bootstrap.json"))
RESULTS["pair_block_vs_all"] = PB
for split, d_p, ci_p in [("rdenet", -0.038, (-0.073, -0.004)),
                         ("hom99", 0.005, (-0.011, 0.023)),
                         ("holdoutprot", -0.004, (-0.040, 0.037))]:
    b = PB[split]["boot"]
    check(f"w_z minus all on {split}", b["delta"], d_p, 1e-3, "Abstract, Results")
    check(f"w_z minus all on {split}: CI lo", b["lo"], ci_p[0], 1e-3, "Abstract, Results")
    check(f"w_z minus all on {split}: CI hi", b["hi"], ci_p[1], 1e-3, "Abstract, Results")
    check(f"w_z minus all on {split}: complexes", b["n_groups"], 116, 0, "Results")

# --------------------- the repository's own headline table, which must agree ----------
# README.md prints the same three rows as Table 1. They drifted apart once already: the
# README carried a reader score from a script that lives in the working repository, under
# a sentence promising that every row recomputes from compare.py here. Parsing the table
# and checking it against the same JSON keeps that from happening again.
README_ROWS = {"rdenet": "0.603 – 0.626", "hom99": "0.573", "holdoutprot": "0.579"}
readme = (ROOT / "README.md").read_text(encoding="utf-8")
for split, reader_cell in README_ROWS.items():
    row = next((l for l in readme.splitlines()
                if l.startswith(f"| `{split}` ")), None)
    assert row is not None, f"README.md: no headline row for {split}"
    cells = [c.strip().replace("**", "") for c in row.split("|")]
    c = json.load(open(ROOT / "docs" / f"comparison_{split}.json"))
    best = c["best_reader"]["reader_per_structure_pcc"]
    # rdenet is a range: the two penalties the same selection returned on identical
    # inputs, alpha 1 (the best score) and alpha 31.6 (the one the difference is quoted
    # at). Everything else is scored at the single penalty its rule returned.
    low = (next(r["reader_per_structure_pcc"] for r in c["penalty_curve"]
                if abs(r["alpha"] - 31.622776601683796) < 1e-9)
           if split == "rdenet" else best)
    want = (f"{low:.3f} – {best:.3f}" if split == "rdenet" else f"{best:.3f}")
    check(f"README row {split}: reader cell matches the curve",
          float(cells[3] == want), 1.0, 0, "README.md")
    check(f"README row {split}: head cell matches the ensemble",
          float(cells[4]), round(c["head_ensemble"]["per_structure_pcc"], 3), 1e-9,
          "README.md")
    RESULTS.setdefault("readme", {})[split] = {"reader cell": cells[3],
                                               "expected": want,
                                               "head cell": cells[4]}

# ------------------------------- SI S6, the inverted third baseline in the release -----
allrel = rel[np.isfinite(rel.discovery_studio) & np.isfinite(rel.experimental_ddg)]
ds, yall = allrel.discovery_studio.values, allrel.experimental_ddg.values
RESULTS["third_baseline"] = {
    "released rows": int(len(allrel)),
    "as shipped": metrics(yall, ds),
    "negated": metrics(yall, -ds),
    "foldx": metrics(allrel.experimental_ddg.values, allrel.foldx.values)}
check("SI S6 released rows", len(allrel), 595, 0, "SI S6")
check("SI S6 as shipped: r", metrics(yall, ds)["pearson"], -0.390, 5e-4, "SI S6")
check("SI S6 as shipped: RMSE", metrics(yall, ds)["rmse"], 5.575, 5e-4, "SI S6")
check("SI S6 negated: r", metrics(yall, -ds)["pearson"], 0.390, 5e-4, "SI S6")
check("SI S6 negated: RMSE", metrics(yall, -ds)["rmse"], 3.073, 5e-4, "SI S6")
check("SI S6 FoldX as shipped: r",
      metrics(yall, allrel.foldx.values)["pearson"], 0.395, 5e-4, "SI S6")
check("SI S6 FoldX as shipped: RMSE",
      metrics(yall, allrel.foldx.values)["rmse"], 5.277, 5e-4, "SI S6")
check("SI S6 on the 586 rows: r", metrics(Y, J.discovery_studio.values)["pearson"],
      -0.414, 5e-4, "SI S6")
check("SI S6 on the 586 rows: rho", metrics(Y, J.discovery_studio.values)["spearman"],
      -0.427, 5e-4, "SI S6")

# --------------------------------------- the four splits, as the Methods describe them --
SP = ROOT / "data" / "split"
folds = {n: pd.read_csv(SP / f"{n}.csv").drop_duplicates("PDB")
         for n in ("rdenet", "ppiformer", "hom99", "holdoutprot")}
RESULTS["splits"] = {n: {"pdbs": int(len(d)), "folds": int(d.fold.nunique())}
                     for n, d in folds.items()}
check("ppiformer ships four folds", folds["ppiformer"].fold.nunique(), 4, 0, "Methods, SI S4")
for n in ("rdenet", "hom99", "holdoutprot"):
    check(f"{n} is three-fold", folds[n].fold.nunique(), 3, 0, "Methods")
# holdoutprot is not the released ppiformer assignment: the Methods now say so
ovl = folds["ppiformer"].set_index("PDB").fold.align(
    folds["holdoutprot"].set_index("PDB").fold, join="inner")
check("holdoutprot differs from the released ppiformer folds",
      float((ovl[0] == ovl[1]).mean() < 1.0), 1.0, 0, "Methods")

# ---------------------------------------------------------------------- report ---------
bad = [c for c in CHECKS if not c[4]]
if "--json" not in sys.argv:
    w = max(len(c[0]) for c in CHECKS)
    print(f"{'quantity'.ljust(w)}  {'recomputed':>12}  {'printed':>10}      where")
    for name, got, printed, tol, ok, where in CHECKS:
        flag = "   " if ok else " !!"
        print(f"{name.ljust(w)}  {got:12.4f}  {printed:10.4f}{flag}   {where}")
    print(f"\n{len(CHECKS) - len(bad)} of {len(CHECKS)} agree with the manuscript.")
    for name, got, printed, tol, ok, where in bad:
        print(f"  MISMATCH  {name}: {got:.4f} recomputed, {printed:.4f} printed ({where})")

OUT.write_text(json.dumps({"checks": [{"quantity": c[0], "recomputed": c[1],
                                       "printed": c[2], "ok": c[4], "where": c[5]}
                                      for c in CHECKS],
                           "values": RESULTS}, indent=1, default=float) + "\n")
if "--json" in sys.argv:
    print(OUT.read_text())
sys.exit(1 if bad else 0)
