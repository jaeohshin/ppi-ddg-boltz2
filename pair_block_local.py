"""Build the 128-wide pair block from the LOCAL Boltz extraction.

Same quantity as pair_block.npz, same cohort and the same row keys, but the
features come from our own Boltz-2 inference (scaled_v1_r10_tplfull) instead of
the PreFold-dG authors' Zenodo pickles. Rows the local extraction does not cover
are dropped, and the authors' arm is written out on exactly those rows too, so
the two can be scored against each other without a row-set difference entering.
"""
import csv, json, sys, time
from pathlib import Path
import numpy as np, joblib

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "reproduction"))
from paths import LOCAL, VARIANT, PREP, join_map, missing, to_numpy

T0 = time.time()
def log(m): print(f"[{time.time()-T0:6.0f}s] {m}", flush=True)
if missing(): sys.exit("missing inputs:\n  " + "\n  ".join(missing()))
log(f"variant {VARIANT}")

AUTH = np.load(HERE / "pair_block.npz", allow_pickle=True)
a_wz, a_y, a_pdbs, a_mut = AUTH["wz"], AUTH["y"], AUTH["pdbs"], AUTH["mut_ids"]
log(f"authors' cache: {a_wz.shape[0]} rows x {a_wz.shape[1]}")

wt_of = {r["mut_id"]: r["wt_id"] for r in csv.DictReader(open(PREP))}
log(f"prepared cohort: {len(wt_of)} mut_id -> wt_id")

jm = json.load(open(join_map())); MUTMAP, WTMAP = jm["mut"], jm["wt"]
log(f"join map: {len(MUTMAP)} mutant, {len(WTMAP)} wild-type records")

def wz_of(sample):
    # paths.to_numpy, not tensor.numpy(): torch 2.2 is built against numpy 1.x and
    # raises "Numpy is not available" under numpy 2. See reproduction/README.md.
    v = np.asarray(to_numpy(sample["wz"]), dtype=np.float32).reshape(-1)
    if v.shape != (128,) or not np.isfinite(v).all():
        raise ValueError("bad wz " + sample["subpath"])
    return v

log("loading local wt pkl")
recs, _ = joblib.load(LOCAL / f"{VARIANT}_wt.pkl")
local_wt = {s["subpath"]: wz_of(s) for s in recs}
del recs
log(f"local wt: {len(local_wt)} records")

log("loading local mut pkl (6.8 GB, this is the slow step)")
recs, _ = joblib.load(LOCAL / f"{VARIANT}_mut.pkl")
local_mut = {s["subpath"]: wz_of(s) for s in recs}
del recs
log(f"local mut: {len(local_mut)} records")

keep, wz_local, why = [], [], {"no wt_id": 0, "mut unmapped": 0, "wt unmapped": 0}
for i, mid in enumerate(a_mut):
    wid = wt_of.get(mid)
    if wid is None: why["no wt_id"] += 1; continue
    ms, ws = MUTMAP.get(mid), WTMAP.get(wid)
    if ms is None or ms not in local_mut: why["mut unmapped"] += 1; continue
    if ws is None or ws not in local_wt:  why["wt unmapped"] += 1; continue
    keep.append(i); wz_local.append(local_mut[ms] - local_wt[ws])

keep = np.asarray(keep)
wz_local = np.stack(wz_local).astype(np.float32)
log(f"covered {len(keep)} of {len(a_mut)} rows; dropped {dict(why)}")

import os
out = str(HERE / "pair_block_local.npz")
np.savez_compressed(out, wz=wz_local, y=a_y[keep], pdbs=a_pdbs[keep],
                    mut_ids=a_mut[keep], variant=np.asarray(VARIANT))
log(f"wrote {out}  {os.path.getsize(out)/2**20:.1f} MiB")

# The authors' arm restricted to these same rows, so the two can be scored without a
# row-set difference entering. Not committed: it is a subset of pair_block.npz, which is.
if os.environ.get("WRITE_AUTHOR_SUBSET"):
    sub = str(HERE / "pair_block_authors_sub.npz")
    np.savez_compressed(sub, wz=a_wz[keep], y=a_y[keep], pdbs=a_pdbs[keep],
                        mut_ids=a_mut[keep])
    log(f"wrote {sub}")

# how close are the two producers on this block, row for row?
cos = (np.sum(wz_local * a_wz[keep], axis=1) /
       (np.linalg.norm(wz_local, axis=1) * np.linalg.norm(a_wz[keep], axis=1) + 1e-12))
log(f"difference-vector cosine against the authors' features: "
    f"median {np.median(cos):.4f}, mean {cos.mean():.4f}, "
    f"10th pct {np.percentile(cos,10):.4f}")
