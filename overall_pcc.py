#!/usr/bin/env python3
"""Pooled ("overall") Pearson r for the full 295,040-feature reader.

    python overall_pcc.py --pickles <dir> --split rdenet

Everything else in this repository reports the per-structure macro-average,
which is the honest statistic: it weights every complex equally and cannot be
inflated by the spread between complexes.  The published figures we are placed
beside also print a pooled correlation over all test mutations, and a table
that leaves our cell empty reads as though the number were missing rather than
unmeasured.  So this script computes it, from the same out-of-fold predictions
`compare.py` fits, and prints the per-structure value beside it so the two can
never be mistaken for each other.

Pooled r here is `pearsonr(y, pred)` over every scored variant in the split --
no minimum group size, which is how the pooled column is defined in the papers
(their >= 10 rule applies to the per-structure column only).  The restricted
figure, over just the complexes the per-structure average uses, is printed too.

Takes the same 25 GB as `reproduce.py` and about five minutes: it is the same fit,
and it reproduces all thirteen per-structure values on the recorded curve, which is
the check that the pooled column belongs to the same model as the headline.

Needs an environment where torch hands arrays to numpy. The pickles hold torch
tensors, so a torch built against numpy 1.x sitting next to numpy 2.x fails here
with `RuntimeError: Numpy is not available` while importing cleanly.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
from scipy import stats

from compare import fit_reader
from prefold_probe.evaluate import per_structure_pcc

T0 = time.time()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pickles", required=True, type=Path)
    ap.add_argument("--split", default="rdenet")
    ap.add_argument("--out", type=Path, default=Path("overall_pcc.json"))
    ap.add_argument("--min-group", type=int, default=10)
    a = ap.parse_args()

    oof, y, pdbs, _ = fit_reader(a.pickles, a.split)
    g = np.asarray(pdbs)
    big = np.isin(g, [q for q in set(g) if (g == q).sum() >= a.min_group])
    print(f"\nsplit {a.split}: {len(y)} variants, {len(set(g))} complexes; "
          f"{big.sum()} variants in the {len(set(g[big]))} complexes with "
          f">= {a.min_group}\n")
    print(f"  {'alpha':>10s}  {'per-structure':>13s}  {'pooled (all)':>12s}  "
          f"{'pooled (>=10)':>13s}")

    curve = []
    for al in sorted(oof):
        pr = oof[al]
        ps, n = per_structure_pcc(pr, y, g)
        pooled = float(stats.pearsonr(y, pr)[0])
        pooled_big = float(stats.pearsonr(y[big], pr[big])[0])
        print(f"  {al:10.4g}  {ps:13.4f}  {pooled:12.4f}  {pooled_big:13.4f}")
        curve.append({"alpha": float(al), "per_structure_pcc": ps,
                      "n_scored": n, "pooled_pcc": pooled,
                      "pooled_pcc_min_group": pooled_big})

    best = max(curve, key=lambda r: r["per_structure_pcc"])
    print(f"\n  per-structure argmax: {best['per_structure_pcc']:.4f} at alpha "
          f"{best['alpha']:g}; its pooled r is {best['pooled_pcc']:.4f}")
    a.out.write_text(json.dumps(
        {"split": a.split, "n_variants": int(len(y)),
         "n_structures": int(len(set(g))), "min_group": a.min_group,
         "curve": curve}, indent=1))
    print(f"  wrote {a.out}  [{time.time() - T0:.0f}s]")


if __name__ == "__main__":
    main()
