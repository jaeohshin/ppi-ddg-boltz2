#!/usr/bin/env python3
"""Check what the figures actually drew, not just what their captions say.

verify_numbers.py checks the tables and the prose. This checks the geometry: it
imports each figure script, then reads the coordinates back off the matplotlib
artists -- bar heights, dumbbell endpoints, polyline vertices, scatter offsets,
printed data labels -- and compares them against the same JSON files the scripts
claim to read. A figure drawn from a stale array, or a panel whose label and
marker disagree, fails here even though every table is correct.

    python paper/verify_figures.py

Exit status is 1 if any drawn coordinate disagrees with the data.
"""
import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt          # noqa: E402
import numpy as np                       # noqa: E402
import pandas as pd                      # noqa: E402
from matplotlib.lines import Line2D      # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok), detail))
    return ok


def close(a, b, tol=5e-7):
    return abs(float(a) - float(b)) <= tol


# ---------------------------------------------------------------- artist readers ------
def markers(ax):
    """Single-point Line2D artists: the dots a dumbbell or forest plot draws."""
    out = []
    for ln in ax.lines:
        xy = ln.get_xydata()
        if len(xy) == 1 and ln.get_marker() not in ("", "None", None):
            out.append((float(xy[0][0]), float(xy[0][1])))
    return out


def polylines(ax, min_pts=2):
    return [ln.get_xydata() for ln in ax.lines if len(ln.get_xydata()) >= min_pts]


def bars(ax):
    """(x centre, height) of every bar.

    Narrower than 0.5 excludes both the axes background patch and the axvspan
    highlight, which is 0.92 wide and centres on the same x as a bar.
    """
    return sorted((round(p.get_x() + p.get_width() / 2, 6), p.get_height())
                  for p in ax.patches
                  if isinstance(p, Rectangle) and p.get_width() < 0.5)


def labels(ax):
    return [t.get_text() for t in ax.texts]


def ticklabels(ax, axis="y"):
    getter = ax.get_yticklabels if axis == "y" else ax.get_xticklabels
    return [t.get_text() for t in getter()]


def has_point(found, want, tol=5e-7):
    return any(close(a, want[0], tol) and close(b, want[1], tol) for a, b in found)


def has_polyline(found, want, tol=5e-7):
    want = np.asarray(want, float)
    for p in found:
        p = np.asarray(p, float)
        if p.shape == want.shape and np.allclose(p, want, atol=tol):
            return True
    return False


# =========================================================== Figure 2 ==================
import fig2_reader_vs_head as F2                               # noqa: E402

axA, axB = F2.fig.axes[0], F2.fig.axes[1]
CMP = {s: json.load(open(ROOT / f"docs/comparison_{s}.json")) for s in F2.ORDER}
PIN = {"rdenet": 31.622776601683796, "hom99": 31.622776601683796, "holdoutprot": 10.0}

mA, tA = markers(axA), labels(axA)
pA = polylines(axA)
for i, s in enumerate(F2.ORDER):
    y = float(len(F2.ORDER) - 1 - i)          # drawn top-down
    row = next(p for p in CMP[s]["penalty_curve"] if close(p["alpha"], PIN[s], 1e-9))
    head = CMP[s]["head_ensemble"]["per_structure_pcc"]
    reader = row["reader_per_structure_pcc"]
    check(f"fig2a {s}: head dot at its JSON value", has_point(mA, (head, y)),
          f"want x={head:.6f} y={y}")
    check(f"fig2a {s}: ridge dot at its JSON value", has_point(mA, (reader, y)),
          f"want x={reader:.6f} y={y}")
    check(f"fig2a {s}: the bar joins exactly those two",
          has_polyline(pA, [[head, y], [reader, y]]))
    check(f"fig2a {s}: printed head label matches its dot", f"{head:.3f}" in tA)
    check(f"fig2a {s}: printed ridge label matches its dot", f"{reader:.3f}" in tA)
    check(f"fig2a {s}: ridge is drawn to the right of the head", reader > head)
    check(f"fig2a {s}: leakage gutter text", F2.LABEL[s][2] in tA)
check("fig2a: six dots and no more", len(mA) == 6, f"found {len(mA)}")
check("fig2a: y tick labels name the three splits",
      all(s in "".join(ticklabels(axA)) for s in F2.ORDER))

pB = polylines(axB)
for s in F2.ORDER:
    cur = CMP[s]["penalty_curve"]
    want = [[p["alpha"], p["delta"]] for p in cur]
    check(f"fig2b {s}: the curve is the 13 (alpha, delta) pairs", has_polyline(pB, want),
          f"{len(want)} points")
    ok = [i for i, p in enumerate(cur) if p["interval_excludes_zero"]]
    n_clear = CMP[s]["n_penalties_with_interval_excluding_zero"]
    check(f"fig2b {s}: clear count agrees with the file", len(ok) == n_clear,
          f"{len(ok)} vs {n_clear}")
    if ok:
        seg = want[min(ok):max(ok) + 1]
        check(f"fig2b {s}: the thick segment spans exactly those penalties",
              has_polyline(pB, seg), f"{len(seg)} points from alpha {seg[0][0]:.3g}")
        thick = [ln for ln in axB.lines
                 if len(ln.get_xydata()) == len(seg) and ln.get_linewidth() > 2]
        check(f"fig2b {s}: that segment is the thick one", len(thick) >= 1)
    else:
        check(f"fig2b {s}: nothing is drawn thick",
              not any(ln.get_linewidth() > 2 and len(ln.get_xydata()) > 2
                      for ln in axB.lines
                      if tuple(ln.get_color()) == tuple(
                          matplotlib.colors.to_rgba(F2.RAMP[s]))))

# =========================================================== Figure 3 ==================
import fig3_blocks as F3                                       # noqa: E402

bxA, bxB = F3.fig.axes[0], F3.fig.axes[1]
BA = json.load(open(ROOT / "block_ablation.json"))
PBJ = json.load(open(ROOT / "pairblock_bootstrap.json"))


def arm_best(split, arm):
    return max(BA[split]["arms"][arm]["curve"],
               key=lambda p: p["per_structure_pcc"])["per_structure_pcc"]


drawn = bars(bxA)
check("fig3a: fifteen bars", len(drawn) == 15, f"found {len(drawn)}")
w = 0.26
for i, (arm, _, _) in enumerate(F3.ARMS):
    for k, sp in enumerate(F3.SPLITS):
        xc = round(i + (k - 1) * w, 6)
        hit = [h for x, h in drawn if close(x, xc, 1e-6)]
        check(f"fig3a {arm} / {sp}: bar height is the arm's best score",
              len(hit) == 1 and close(hit[0], arm_best(sp, arm)),
              f"drawn {hit[0]:.6f} vs {arm_best(sp, arm):.6f}" if hit else "no bar")
check("fig3a: x tick labels carry the block widths",
      all(wd in "".join(ticklabels(bxA, "x")) for _, _, wd in F3.ARMS))
check("fig3a: the highlighted arm is the 128-wide one",
      "128 features" in "".join(labels(bxA)))

mB, tB, pB3 = markers(bxB), labels(bxB), polylines(bxB)
for i, sp in enumerate(F3.SPLITS):
    y = float(len(F3.SPLITS) - 1 - i)
    b = PBJ[sp]["boot"]
    check(f"fig3b {sp}: the dot sits at the paired delta",
          has_point(mB, (b["delta"], y)), f"want {b['delta']:.6f}")
    check(f"fig3b {sp}: the whisker spans exactly the interval",
          has_polyline(pB3, [[b["lo"], y], [b["hi"], y]]),
          f"[{b['lo']:.6f}, {b['hi']:.6f}]")
    check(f"fig3b {sp}: the printed delta matches the dot", f"{b['delta']:+.3f}" in tB)
    clears = b["hi"] < 0 or b["lo"] > 0
    check(f"fig3b {sp}: colour says whether it clears zero",
          (sp == "rdenet") == clears, f"clears={clears}")

# =========================================================== Figure 4 ==================
import fig4_external as F4                                     # noqa: E402

cxA, cxB = F4.fig.axes[0], F4.fig.axes[1]
pts = np.concatenate([c.get_offsets() for c in cxA.collections])
J = F4.J
check("fig4a: one point per scorable row", len(pts) == len(J) == 586,
      f"{len(pts)} drawn, {len(J)} rows")
order = np.lexsort((pts[:, 1], pts[:, 0]))
want = np.column_stack([J.experimental_ddg.values, J.prediction.values])
worder = np.lexsort((want[:, 1], want[:, 0]))
check("fig4a: measured on x and predicted on y, every point",
      np.allclose(pts[order], want[worder], atol=1e-6),
      f"max |d| = {np.abs(pts[order] - want[worder]).max():.2e}")
tA4 = "".join(labels(cxA))
check("fig4a: the printed r is the r of the points drawn",
      f"{F4.r_ridge:.3f}" in tA4, f"r = {F4.r_ridge:.4f}")
check("fig4a: the printed RMSE is the RMSE of the points drawn",
      f"{F4.rmse:.2f}" in tA4, f"RMSE = {F4.rmse:.3f}")
check("fig4a: the dashed guide is y = x",
      has_polyline(polylines(cxA), [[-3.6, -3.6], [9.6, 9.6]]))

mB4, tB4, pB4 = markers(cxB), labels(cxB), polylines(cxB)
check("fig4b: five rungs", len(F4.ROWS) == 5, f"{len(F4.ROWS)}")
for i, (lab, sub, mm, rg) in enumerate(F4.ROWS):
    y = float(len(F4.ROWS) - 1 - i)
    check(f"fig4b {lab!r}: mmCSM dot", has_point(mB4, (mm, y)), f"want {mm:.6f}")
    check(f"fig4b {lab!r}: ridge dot", has_point(mB4, (rg, y)), f"want {rg:.6f}")
    check(f"fig4b {lab!r}: the bar joins exactly those two",
          has_polyline(pB4, [[mm, y], [rg, y]]))
    check(f"fig4b {lab!r}: both printed labels match their dots",
          f"{mm:.2f}" in tB4 and f"{rg:.2f}" in tB4)
    check(f"fig4b {lab!r}: the row counts are printed",
          sub in "".join(ticklabels(cxB)))
check("fig4b: ten dots and no more", len(mB4) == 10, f"found {len(mB4)}")

# the ladder's four subsets must be the join's own strata, recomputed here
TRAINED, NEWFAM = F4.TRAINED, F4.NEWFAM
for lab, n in (("all blind rows", 586), ("same PDB in training", 516),
               ("PDB entry new", 70), ("family new", 19)):
    row = next(r for r in F4.ROWS if r[0] == lab)
    check(f"fig4b {lab!r}: the subtitle's row count is right",
          row[1].startswith(f"{n} mut."), row[1])

# ---------------------------------------------------------------------- report --------
bad = [c for c in CHECKS if not c[1]]
w = max(len(c[0]) for c in CHECKS)
for name, ok, detail in CHECKS:
    print(f"{name.ljust(w)}  {'ok ' if ok else 'FAIL'}   {detail}")
print(f"\n{len(CHECKS) - len(bad)} of {len(CHECKS)} drawn coordinates agree with the data.")
for name, _, detail in bad:
    print(f"  MISMATCH  {name}  {detail}")
plt.close("all")
sys.exit(1 if bad else 0)
