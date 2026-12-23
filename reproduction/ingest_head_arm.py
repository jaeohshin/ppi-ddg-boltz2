#!/usr/bin/env python3
"""Carry a local-feature head run into head_predictions/, keyed the authors' way.

The head runs on our own features write `oof_predictions.csv` keyed by SKEMPI
`Mutation(s)_PDB` in SKEMPI's own token order. The authors' cohort, and so every
file already in head_predictions/, uses `Mutation(s)_cleaned` sorted. SKEMPI
prints both numbering columns in the same token order on every row, so zipping
them gives a per-(complex, chain) position dictionary -- the same construction as
build_join.py, repeated here because this script must run without the feature
pickles that one needs.

Translating on the way in is what lets head_arm.py read the committed files with
no SKEMPI and no pickles.

    python reproduction/ingest_head_arm.py --split holdoutprot \
        --runs /data/work/prefold-dg-mechanism/results \
        --skempi /data/work/prefold-dg-mechanism/data/skempi_v2.csv
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import io
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SEEDS = (42, 1337, 2024)
TOK = re.compile(r'^([ACDEFGHIKLMNPQRSTVWY])([A-Za-z0-9])(-?\d+[A-Za-z]?)([ACDEFGHIKLMNPQRSTVWY])$')


def position_dictionary(skempi: Path) -> dict[tuple[str, str, str], str]:
    out, conflict = {}, 0
    with open(skempi) as fh:
        for r in csv.DictReader(fh, delimiter=';'):
            a, b = r['Mutation(s)_PDB'].split(','), r['Mutation(s)_cleaned'].split(',')
            if len(a) != len(b):
                continue
            for x, y in zip(a, b):
                mx, my = TOK.match(x), TOK.match(y)
                if not mx or not my:
                    continue
                if (mx.group(1), mx.group(2), mx.group(4)) != (my.group(1), my.group(2), my.group(4)):
                    continue
                k = (r['#Pdb'], mx.group(2), mx.group(3))
                if k in out and out[k] != my.group(3):
                    conflict += 1
                out[k] = my.group(3)
    print(f"position dictionary: {len(out):,} entries, {conflict} conflicts")
    if conflict:
        raise SystemExit("refusing to ingest: the position dictionary is not consistent")
    return out


def chain_variants(prefix: str) -> list[str]:
    p = prefix.split('_')
    out = [prefix]
    if len(p) >= 5:
        for i in (3, 4):
            q = list(p); q[i] = q[i][::-1]; out.append('_'.join(q))
        q = list(p); q[3], q[4] = q[4], q[3]; out.append('_'.join(q))
        q = list(p); q[3], q[4] = q[4][::-1], q[3][::-1]; out.append('_'.join(q))
    return out


def normalise(subpath: str, to_cleaned) -> str | None:
    prefix, _, tail = subpath.rpartition('_')
    pdb = prefix[len('boltz_results_'):]
    for cand_pdb, cand_prefix in ([(pdb, prefix)] +
                                 [(p[len('boltz_results_'):], p) for p in chain_variants(prefix)[1:]]):
        toks = []
        for t in tail.split(','):
            m = TOK.match(t)
            if not m:
                return None
            p = to_cleaned.get((cand_pdb, m.group(2), m.group(3)))
            if p is None:
                toks = None; break
            toks.append(m.group(1) + m.group(2) + p + m.group(4))
        if toks:
            return f"{cand_prefix}_{','.join(sorted(toks))}"
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", required=True)
    ap.add_argument("--runs", type=Path, required=True,
                    help="directory holding head_<split>_tplfull/subtract/seed_N/")
    ap.add_argument("--skempi", type=Path, required=True)
    ap.add_argument("--variant", default="tplfull")
    a = ap.parse_args()

    to_cleaned = position_dictionary(a.skempi)
    rows_by_seed = {}
    for s in SEEDS:
        src = a.runs / f"head_{a.split}_{a.variant}" / "subtract" / f"seed_{s}" / "oof_predictions.csv"
        rows, unmapped = [], 0
        with open(src) as fh:
            for r in csv.DictReader(fh):
                k = normalise(r["mut_id"], to_cleaned)
                if k is None:
                    unmapped += 1; continue
                rows.append((r["pdb"], k, r["fold"], r["true_ddg"], r["pred_ddg"]))
        print(f"seed {s}: {len(rows):,} normalised, {unmapped} unmapped")
        if unmapped:
            raise SystemExit(f"refusing to ingest: {unmapped} rows could not be keyed")
        rows_by_seed[s] = rows

    # keys two local rows share: SKEMPI duplicate affinity entries the authors'
    # cohort aggregates and the local run keeps. Dropped on both sides.
    dup = {k for k, n in collections.Counter((r[0], r[1]) for r in rows_by_seed[SEEDS[0]]).items() if n > 1}
    print(f"duplicate normalised keys dropped: {len(dup)}")

    for s, rows in rows_by_seed.items():
        keep = sorted((r for r in rows if (r[0], r[1]) not in dup), key=lambda t: (t[0], t[1]))
        buf = io.StringIO()
        w = csv.writer(buf)
        w.writerow(["pdb", "mut_id", "fold", "true_ddg", "pred_ddg"])
        w.writerows(keep)
        out = ROOT / "head_predictions" / f"head_{a.split}_{a.variant}_seed{s}.csv.gz"
        out.write_bytes(gzip.compress(buf.getvalue().encode(), mtime=0))
        back = sum(1 for _ in csv.DictReader(gzip.open(out, "rt")))
        assert back == len(keep), (back, len(keep))
        print(f"  {out.name}: {len(keep):,} rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
