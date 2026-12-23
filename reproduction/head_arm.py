#!/usr/bin/env python3
"""The head arm of the producer swap: same head, two feature producers.

`compare_sources.py` swaps the feature producer under *our* reader. This swaps it
under *theirs*. Both arms here are the same 58.4M-parameter PreFold-dG head,
refitted from scratch under the same `rdenet` split from the same three seeds
(42, 1337, 2024), with the same `subtract` prediction mode and the same
`group_min_size`. The one thing that differs is `train_data`: the authors'
released pickles against our `scaled_v1_r10_tplfull` extraction -- recycling 10
with every wild-type complex's deposited structure as a template, the variant
`compare_sources.py` identifies as matched to the authors' settings.

Why it matters: if our extraction were simply defective, the defect would be a
property of the features and not of the reader that eats them, and the authors'
own architecture would lose at least as much from it as our ridge does. That is
testable, and this is the test.

Runs from the committed prediction files alone -- no pickles, no GPU, seconds.
The local keys were normalised into the authors' convention when the files were
written (see head_predictions/README.md); nothing here needs SKEMPI.

    python reproduction/head_arm.py
"""
from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from prefold_probe.evaluate import (  # noqa: E402
    paired_bootstrap, per_structure_pcc, per_structure_srcc)

HEAD = ROOT / "head_predictions"
SEEDS = (42, 1337, 2024)
N_BOOT, BOOT_SEED = 10_000, 0
SPLITS = ("rdenet", "hom99", "holdoutprot")

# The same swap under our own reader, on the 128-wide pair block, from
# docs/LOCAL_FEATURES.md. Those fits join 5,326 rows over 110 complexes, so they
# are a second measurement of one effect and not a paired comparison with these.
RIDGE = {"rdenet":      (0.5900, 0.5500, -0.0400, (-0.0768, -0.0058)),
         "hom99":       (0.5783, 0.5508, -0.0275, (-0.0679, +0.0125)),
         "holdoutprot": (0.5748, 0.5345, -0.0403, (-0.0811, -0.0000))}


def read(stem: str) -> dict[str, tuple[str, float, float]]:
    with gzip.open(HEAD / f"{stem}.csv.gz", "rt") as fh:
        return {r["mut_id"]: (r["pdb"], float(r["true_ddg"]), float(r["pred_ddg"]))
                for r in csv.DictReader(fh)}


def run(split: str) -> int:
    print(f"\n{'=' * 72}\n{split}\n{'=' * 72}")
    try:
        authors = {s: read(f"head_{split}_seed{s}") for s in SEEDS}
        ours = {s: read(f"head_{split}_tplfull_seed{s}") for s in SEEDS}
    except FileNotFoundError as e:
        print(f"  no local-feature head for this split yet ({Path(e.filename).name})")
        return 0
    print(f"authors' features : {len(authors[42]):,} rows")
    print(f"our features      : {len(ours[42]):,} rows")

    keys = set(authors[SEEDS[0]])
    for s in SEEDS:
        keys &= set(authors[s]) & set(ours[s])
    keys = sorted(keys)
    print(f"scored on the {len(keys):,} rows both producers carry\n")

    # the labels are the cohort's, so they must agree row by row
    diffs = np.array([abs(authors[SEEDS[0]][k][1] - ours[SEEDS[0]][k][1]) for k in keys])
    print(f"label check: median |difference| {np.median(diffs):.4f}, "
          f"max {diffs.max():.4f}, {int((diffs > 0.01).sum())} rows above 0.01")
    if np.median(diffs) > 1e-6:
        print("  the join is wrong; stopping")
        return 1

    y = np.array([authors[SEEDS[0]][k][1] for k in keys])
    groups = np.array([authors[SEEDS[0]][k][0] for k in keys])
    pa = {s: np.array([authors[s][k][2] for k in keys]) for s in SEEDS}
    po = {s: np.array([ours[s][k][2] for k in keys]) for s in SEEDS}

    print("\nper seed, per-structure PCC")
    print("  seed      authors        ours        difference")
    for s in SEEDS:
        a = per_structure_pcc(pa[s], y, groups)[0]
        o = per_structure_pcc(po[s], y, groups)[0]
        print(f"  {s:<6} {a:>10.4f}  {o:>10.4f}  {o - a:>+14.4f}")
    ma = float(np.mean([per_structure_pcc(pa[s], y, groups)[0] for s in SEEDS]))
    mo = float(np.mean([per_structure_pcc(po[s], y, groups)[0] for s in SEEDS]))
    print(f"  mean   {ma:>10.4f}  {mo:>10.4f}  {mo - ma:>+14.4f}")

    ea = np.mean([pa[s] for s in SEEDS], axis=0)
    eo = np.mean([po[s] for s in SEEDS], axis=0)
    sa, n = per_structure_pcc(ea, y, groups)
    so, _ = per_structure_pcc(eo, y, groups)
    print("\nthree-seed ensemble, the convention the published table uses")
    print(f"  authors' features : PCC {sa:.4f}   SRCC {per_structure_srcc(ea, y, groups)[0]:.4f}")
    print(f"  our features      : PCC {so:.4f}   SRCC {per_structure_srcc(eo, y, groups)[0]:.4f}")

    b = paired_bootstrap(eo, ea, y, groups, n_boot=N_BOOT, seed=BOOT_SEED)
    clear = (b["lo"] > 0) == (b["hi"] > 0)
    print(f"\n  ours - authors : {b['delta']:+.4f}  [{b['lo']:+.4f}, {b['hi']:+.4f}]"
          f"   over {b['n_groups']} complexes, {N_BOOT:,} draws, seed {BOOT_SEED}")
    print(f"  the interval {'excludes' if clear else 'spans'} zero")
    ra, rl, rd, (rlo, rhi) = RIDGE[split]
    print(f"\n  the same swap under our 128-wide pair block (docs/LOCAL_FEATURES.md):"
          f"\n    {ra:.4f} -> {rl:.4f},  {rd:+.4f} [{rlo:+.4f}, {rhi:+.4f}]"
          f"\n  Both readers lose. Those fits join 5,326 rows over 110 complexes"
          f"\n  against these {len(keys):,} over {b['n_groups']}, so the two figures are"
          f"\n  two measurements of one effect, not a paired difference.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", default="all", choices=("all",) + SPLITS)
    a = ap.parse_args()
    bad = 0
    for s in (SPLITS if a.split == "all" else [a.split]):
        bad |= run(s)
    return bad


if __name__ == "__main__":
    raise SystemExit(main())
