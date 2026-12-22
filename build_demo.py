"""Build demo.ipynb.

The notebook is generated, never hand-edited: it is 24 cells of which 11 are
code, and the Colab form titles below must stay in step with them. Edit this
file, run it, then execute the notebook to refill the outputs that are committed
with it:

    python build_demo.py
    jupyter nbconvert --to notebook --execute --inplace demo.ipynb

Executing it takes about a minute, almost all of it in Block 0. Everything the
notebook reads is in this repository, so it needs no arguments and no network.
"""
import json, pathlib

HERE = pathlib.Path(__file__).resolve().parent
C = []
def _lines(s):
    ls = s.strip("\n").split("\n")
    return [l + "\n" for l in ls[:-1]] + [ls[-1]]
def md(s): C.append({"cell_type":"markdown","metadata":{},"source":_lines(s)})
def code(s): C.append({"cell_type":"code","execution_count":None,"metadata":{},
                       "outputs":[],"source":_lines(s)})

md(r"""
# Predicting ΔΔG of protein–protein interactions from frozen Boltz-2 representations

**A demonstration for review.**

| | |
|---|---|
| **1. Head-to-head against mmCSM-PPI** | On mmCSM-PPI's own published blind test, scored on the same rows, our model reaches Pearson **0.865** against its **0.702**, and cuts RMSE from 2.04 to **1.44 kcal/mol**. The paired difference is **+0.163**, 95% CI [+0.06, +0.35] — an interval clear of zero. |
| **2. What that win is, and is not** | The blind set is split by *mutation count*, so 88% of its rows sit on complexes the training set contains. Graded by how strict the test is, the margin shrinks monotonically and does not survive a genuinely new protein family — for either model. |
| **3. What is doing the work** | A closed-form ridge on these representations matches or beats a 58.4M-parameter trained head on the same inputs and folds, and **128 of the 295,040 features carry the signal.** |

### How this notebook is organised

**Block 0 is preparation. Run it before the review, not during it.** It takes about a
minute: it checks and downloads every input, loads them, and does all of the arithmetic —
the bootstrap intervals are 10,000 resamples each and that is where the minute goes.

**Everything after Block 0 is instant.** Each part prints its table and draws its figure
from values already in memory, so you can run a cell, talk to it, and move on without
waiting in front of an audience.

Two exceptions, both marked where they appear and both deliberate:

- **Part 4 refits the model live**, in about five seconds, and checks that it reproduces
  the committed number. It is there for the reviewer who wants to see the model run
  rather than see its output.
- **Part 5 is the worked example.** Change one variable to any complex in the cohort and
  the per-mutation table and plot redraw.

### Requirements

`numpy`, `pandas`, `scipy`, `matplotlib`, `jupyter`. Nothing else. **No GPU and no model
training.** The whole clone is 9 MB, including `pair_block.npz` — the 128 numbers per
variant that Part 4 refits the model from. The 6.8 GB Boltz-2 pickles are needed only to
rebuild that cache from the raw structures, which this notebook never does. Block 0
fetches anything missing.
""")

md(r"""
## Block 0 — Preparation

**Run this once, before the review.** Everything after it is display only.

It locates the repository, reports library versions, verifies every input file and
downloads any that are absent, loads the data, and computes every number and interval the
rest of the notebook shows. It prints a readiness line when it is done.
""")

code(r'''
import os, sys, json, gzip, hashlib, subprocess, time, urllib.request, warnings, contextlib
from pathlib import Path
T0 = time.time()
def step(msg): print(f"[{time.time()-T0:5.1f}s] {msg}", flush=True)

# ---------------------------------------------------------------- 1. the repository ---
def find_root(start=None):
    p = Path(start or os.getcwd()).resolve()
    for cand in [p, *p.parents]:
        if (cand / "pair_block_scores.json").exists() and (cand / "mmcsm-ppi").is_dir():
            return cand
    raise SystemExit("not inside a clone")
REPO = "https://github.com/jaeohshin/ppi-ddg-boltz2.git"

def clone_here():
    """Colab, or any bare environment: fetch the repository and work inside it."""
    dest = Path.cwd() / "ppi-ddg-boltz2"
    if not (dest / "pair_block_scores.json").exists():
        print(f"no repository here — cloning {REPO}")
        subprocess.run(["git", "clone", "--depth", "1", "-q", REPO, str(dest)], check=True)
    return dest.resolve()

try:
    ROOT = find_root()
except SystemExit:
    ROOT = clone_here()
MM = ROOT / "mmcsm-ppi"
sys.path.insert(0, str(ROOT))          # so prefold_probe is importable without installing
step(f"repository {ROOT}")

import numpy as np, pandas as pd, scipy, matplotlib
from scipy import stats
from scipy.linalg import cho_factor, cho_solve
step("python " + sys.version.split()[0] + "   " +
     "   ".join(f"{m.__name__} {m.__version__}" for m in (np, pd, scipy, matplotlib)))
if tuple(int(x) for x in np.__version__.split(".")[:2]) < (1, 22):
    print("  !! numpy below 1.22 — the fits were run under 2.2.4.")

# ---------------------------------------------------------------- 2. the input files ---
RAW = "https://raw.githubusercontent.com/jaeohshin/ppi-ddg-boltz2/main/"
REQUIRED = {
    "docs/comparison_rdenet.json":      "reader vs head, rdenet split",
    "docs/comparison_hom99.json":       "reader vs head, hom99 split",
    "docs/comparison_holdoutprot.json": "reader vs head, holdoutprot split",
    "pair_block_scores.json":           "the 128-feature pair block, 37 penalties, 4 splits",
    "pair_block.npz":                   "the model's input: 128 features per variant (Part 4)",
    "head_predictions/SHA256SUMS":      "digests of the trained head's predictions",
    "reader_predictions/METADATA.json": "the penalty and score our predictions reproduce",
    "mmcsm-ppi/data/predictions_boltz_block_ridge_cohort1237.csv": "our blind-set predictions",
    "mmcsm-ppi/data/families_0.99.json":        "99%-identity sequence families",
    "mmcsm-ppi/data/blind_complexes.txt":       "blind complexes, marked for training membership",
    "mmcsm-ppi/data/family_split/RESULTS.json": "leave-one-family-out refit",
    "mmcsm-ppi/data/release/blindtest.csv":     "mmCSM-PPI blind test: labels and 3 baselines",
}
for s in ("rdenet", "hom99", "holdoutprot"):
    REQUIRED[f"reader_predictions/reader_{s}.csv.gz"] = f"our predictions, {s}"
    REQUIRED[f"data/split/{s}.csv"] = f"the {s} fold assignment"
    for sd in (42, 1337, 2024):
        REQUIRED[f"head_predictions/head_{s}_seed{sd}.csv.gz"] = f"trained head, {s} seed {sd}"

# pair_block.npz is the model's input: 128 numbers per variant, 2.6 MB for the whole
# cohort. Part 4 refits from it. If it is ever absent -- a partial checkout, a fetch that
# failed -- Part 4 says how to rebuild it and skips; nothing else needs it.
CACHE = ROOT / "pair_block.npz"

def absent(): return [r for r in REQUIRED if not (ROOT/r).exists() or (ROOT/r).stat().st_size == 0]
gaps = absent()
if gaps:
    step(f"{len(gaps)} file(s) missing — fetching")
    for rel in gaps:
        dest = ROOT / rel; dest.parent.mkdir(parents=True, exist_ok=True)
        try:
            urllib.request.urlretrieve(RAW + rel, dest)
            print(f"    fetched {rel}  ({dest.stat().st_size/1024:,.0f} KB)")
        except Exception as exc:
            print(f"    could not fetch {rel}: {exc}")
    gaps = absent()
if gaps:
    print("\n  STOP — still missing, and the parts that need them will fail:")
    for g in gaps: print(f"    {g}  ({REQUIRED[g]})")
else:
    mb = sum((ROOT/r).stat().st_size for r in REQUIRED) / 1024**2
    step(f"all {len(REQUIRED)} inputs present, {mb:.1f} MB")


# ---------------------------------------------------------------- 3. scoring helpers ---
# Both conventions follow prefold_probe/evaluate.py, the authority for every committed
# number. Intervals resample WHOLE COMPLEXES, never individual mutations: resampling
# mutations holds the complex set fixed and understates the spread. A difference between
# two models is always PAIRED -- both scored on the same resampled complexes in each draw
# -- so the interval belongs to the difference, not to either score alone.
N_BOOT, SEED = 10_000, 0

def scores(pred, y):
    pred, y = np.asarray(pred, float), np.asarray(y, float)
    return {"pearson": float(stats.pearsonr(pred, y)[0]),
            "spearman": float(stats.spearmanr(pred, y)[0]),
            "rmse": float(np.sqrt(np.mean((pred-y)**2))),
            "mae": float(np.mean(np.abs(pred-y)))}

# A resample of a 19-row stratum can draw one complex over and over, which makes an
# input constant: scipy warns and returns nan, and the nan is dropped below. Silence
# that one warning so Block 0's output stays readable; nothing else is hidden.
_CONST = tuple(c for c in (getattr(stats, "ConstantInputWarning", None),
                           getattr(stats, "NearConstantInputWarning", None)) if c)
@contextlib.contextmanager
def _quiet():
    with warnings.catch_warnings():
        for c in _CONST: warnings.simplefilter("ignore", c)
        yield

def _draws(groups, n_boot=N_BOOT, seed=SEED):
    rng = np.random.default_rng(seed); uniq = np.unique(groups)
    where = {g: np.where(groups == g)[0] for g in uniq}
    for _ in range(n_boot):
        yield np.concatenate([where[g] for g in rng.choice(uniq, uniq.size, replace=True)])

def ci_pearson(pred, y, groups, **kw):
    pred, y = np.asarray(pred, float), np.asarray(y, float)
    with _quiet():
        v = [stats.pearsonr(pred[s], y[s])[0] for s in _draws(groups, **kw)]
    return tuple(np.percentile([x for x in v if np.isfinite(x)], [2.5, 97.5]))

def paired_ci(a, b, y, groups, metric="pearson", **kw):
    f = stats.pearsonr if metric == "pearson" else stats.spearmanr
    a, b, y = (np.asarray(v, float) for v in (a, b, y)); d = []
    with _quiet():
        for s in _draws(groups, **kw):
            ra, rb = f(a[s], y[s])[0], f(b[s], y[s])[0]
            if np.isfinite(ra) and np.isfinite(rb): d.append(ra - rb)
    lo, hi = np.percentile(d, [2.5, 97.5])
    return float(f(a, y)[0] - f(b, y)[0]), float(lo), float(hi), bool(lo > 0 or hi < 0)

def verdict(lo, hi):
    return "favours us" if lo > 0 else "favours mmCSM-PPI" if hi < 0 else "undetermined"

# ---------------------------------------------------------------- 4. figure style ------
import matplotlib.pyplot as plt
plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 220, "figure.facecolor": "white",
    "axes.facecolor": "white", "font.size": 12, "axes.titlesize": 13,
    "axes.labelsize": 12, "axes.titlelocation": "left", "axes.titlepad": 12,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c8c8c8",
    "axes.labelcolor": "#191919", "text.color": "#191919",
    "xtick.color": "#666666", "ytick.color": "#666666",
    "xtick.labelsize": 11, "ytick.labelsize": 11, "grid.color": "#e8e8e8",
    "grid.linewidth": 0.8, "lines.linewidth": 2.0, "legend.frameon": False,
    "legend.fontsize": 11})
OURS, OTHER, THIRD, MUTED, INK, SUBTLE = ("#257de0", "#f47230", "#00b894",
                                          "#8c8c8c", "#191919", "#666666")
KCAL = 1.364      # log10 Kd ratio -> kcal/mol

# ---------------------------------------------------------------- 5. Part 1 and 2 ------
step("scoring the mmCSM-PPI blind test")
blind = pd.read_csv(MM / "data/release/blindtest.csv")
mine  = pd.read_csv(MM / "data/predictions_boltz_block_ridge_cohort1237.csv")
# Mutations are matched as a SET: the released files do not agree on ordering, and a
# positional match silently drops rows. PDB id = first four characters, upper case.
key = lambda p, m: (str(p).upper()[:4], frozenset(str(m).upper().split(",")))
blind["key"] = [key(p, m) for p, m in zip(blind.pdb_file, blind.mutations)]
mine["key"]  = [key(p, m) for p, m in zip(mine.pdb, mine.mutations)]
joined = blind.merge(mine[["key", "prediction"]], on="key", how="inner").copy()
joined["pdb"] = joined.pdb_file.str.lower().str[:4]
y, groups = joined.experimental_ddg.values, joined.pdb.values

METHODS = {"Boltz block ridge (ours)": joined.prediction.values,
           "mmCSM-PPI": joined["mmCSM-PPI"].values,
           "FoldX": joined.foldx.values,
           "Discovery Studio": joined.discovery_studio.values}
rows = []
for nm, pr in METHODS.items():
    s = scores(pr, y); lo, hi = ci_pearson(pr, y, groups)
    rows.append({"method": nm, "Pearson": s["pearson"], "95% CI": f"[{lo:+.3f}, {hi:+.3f}]",
                 "Spearman": s["spearman"], "RMSE": s["rmse"], "MAE": s["mae"]})
blind_table = pd.DataFrame(rows).set_index("method")
BLIND_P = paired_ci(joined.prediction.values, joined["mmCSM-PPI"].values, y, groups)
BLIND_S = paired_ci(joined.prediction.values, joined["mmCSM-PPI"].values, y, groups,
                    metric="spearman")

step("grading the margin by how strict the test is")
fam = json.load(open(MM / "data/families_0.99.json"))
new_fam = {p.lower() for p in fam["blind_new_family_pdbs"]}
trained = set()
for line in open(MM / "data/blind_complexes.txt"):
    parts = line.strip().split()
    if parts and not parts[0].startswith(("#", "[")) and len(parts) > 1 and parts[1] == "*":
        trained.add(parts[0].lower())
LADDER = [("everything", joined),
          ("the same PDB entry is in training", joined[joined.pdb.isin(trained)]),
          ("the PDB entry is new", joined[~joined.pdb.isin(trained)]),
          ("the protein family is new", joined[joined.pdb.isin(new_fam)])]
ladder_rows, forest = [], []
for label, sub in LADDER:
    yy, gg = sub.experimental_ddg.values, sub.pdb.values
    # N_BOOT, not fewer: the first rung is the whole blind set, so it is the same paired
    # difference Part 1 reports. At a different draw count it would print a different
    # interval for one number, which reads as a contradiction.
    d, lo, hi, _ = paired_ci(sub.prediction.values, sub["mmCSM-PPI"].values, yy, gg)
    # The last rung carries no verdict. Its seven complexes were not chosen as a test of
    # out-of-family transfer: they are what remained after filtering someone else's blind
    # set, five of them contributing one row each. A number that small, arrived at by
    # subtraction, can report what it measured but cannot declare a winner.
    v = "" if label is LADDER[-1][0] else verdict(lo, hi)
    ladder_rows.append({"the blind rows where…": label, "rows": len(sub),
                        "complexes": sub.pdb.nunique(),
                        "mmCSM-PPI": stats.pearsonr(sub["mmCSM-PPI"].values, yy)[0],
                        "ours": stats.pearsonr(sub.prediction.values, yy)[0],
                        "difference": d, "95% CI": f"[{lo:+.3f}, {hi:+.3f}]", "": v})
    forest.append((label, d, lo, hi, v, len(sub), sub.pdb.nunique()))
ladder = pd.DataFrame(ladder_rows)
lofo = json.load(open(MM / "data/family_split/RESULTS.json"))

# ---------------------------------------------------------------- 6. Part 3 ------------
step("reading the SKEMPI split comparisons")
# The penalty is PINNED per split rather than taken from each file's best_reader key. On
# rdenet, best_reader is alpha 1 at 0.6264 -- taking it would quote the project's weakest
# claim as its strongest, because there the interval spans zero at all 13 penalties.
PINNED = {"rdenet": 31.6227766016838, "hom99": 31.6227766016838, "holdoutprot": 10.0}
pair_block = json.load(open(ROOT / "pair_block_scores.json"))
CMP = {s: json.load(open(ROOT / f"docs/comparison_{s}.json")) for s in PINNED}
rows = []
for split, alpha in PINNED.items():
    pt = min(CMP[split]["penalty_curve"], key=lambda p: abs(p["alpha"] - alpha))
    lo, hi = pt["ci95"]
    rows.append({"split": split, "ours (295,040 feat.)": pt["reader_per_structure_pcc"],
                 # the head column is three seeds AVERAGED then scored once, not the mean
                 # of three scores; the published table reports the ensemble
                 "head (58.4M param.)": CMP[split]["head_ensemble"]["per_structure_pcc"],
                 "ours − head": pt["delta"], "95% CI": f"[{lo:+.4f}, {hi:+.4f}]",
                 "": "clears zero" if pt["interval_excludes_zero"] else "spans zero",
                 "pair block (128 feat.)": pair_block[split]["best"]["per_structure_pcc"],
                 # Two penalties, because the two columns are two different models and
                 # each is reported at its own. Printing one alpha beside both invites the
                 # reader to check the pair block at the main column's alpha and find a
                 # different number -- on holdoutprot, 0.5363 rather than 0.5759.
                 "α ours": pt["alpha"],
                 "α pair block": pair_block[split]["best"]["alpha"]})
skempi = pd.DataFrame(rows).set_index("split")

# ---------------------------------------------------------------- 7. predictions -------
step("loading and verifying the committed per-variant predictions")
def load_verified(folder):
    want = {}
    for line in open(ROOT / folder / "SHA256SUMS"):
        line = line.strip()
        if line and not line.startswith("#"):
            want[Path(line.split()[-1].lstrip("*")).name] = line.split()[0]
    out, bad = {}, []
    for f in sorted((ROOT / folder).glob("*.csv.gz")):
        plain = f.name[:-3]
        if plain not in want: continue
        if hashlib.sha256(gzip.open(f, "rb").read()).hexdigest() != want[plain]:
            bad.append(f.name)
        out[plain[:-4]] = pd.read_csv(f)
    return out, bad, len(want)

HEAD, bad_h, n_h = load_verified("head_predictions")
READER, bad_r, n_r = load_verified("reader_predictions")
if bad_h or bad_r: print("  DIGEST MISMATCH:", bad_h + bad_r)
step(f"verified {len(HEAD)}/{n_h} head files and {len(READER)}/{n_r} of ours against SHA256SUMS")
READER_META = json.load(open(ROOT / "reader_predictions/METADATA.json"))

# The head column everywhere below is the three seeds AVERAGED and scored once -- the
# convention the published table reports. Part 5 compares against this same ensemble, so
# a per-complex count there cannot disagree with the headline in Part 3.
def head_ensemble_frame(split, seeds=(42, 1337, 2024)):
    parts = [HEAD[f"head_{split}_seed{s}"].set_index("mut_id") for s in seeds]
    out = parts[0][["pdb", "fold", "true_ddg"]].copy()
    out["pred_ddg"] = np.mean([p.loc[out.index, "pred_ddg"].to_numpy() for p in parts], axis=0)
    return out.reset_index()
HEAD_ENS = {s: head_ensemble_frame(s) for s in ("rdenet", "hom99", "holdoutprot")}

MIN_GROUP = 10                                   # prefold_probe/evaluate.py
def per_complex_r(df):
    out = {}
    for p, g in df.groupby("pdb"):
        if len(g) >= MIN_GROUP:
            r = stats.pearsonr(g.pred_ddg, g.true_ddg)[0]
            if np.isfinite(r): out[p] = r
    return out

print(f"\n{'='*78}\nREADY — {time.time()-T0:.0f} seconds. Everything below this cell is instant.")
print(f"{len(joined)} blind-set mutations over {joined.pdb.nunique()} complexes; "
      f"{len(READER['reader_holdoutprot']):,} SKEMPI variants over "
      f"{READER['reader_holdoutprot'].pdb.nunique()} complexes.\n{'='*78}")
''')

# ---------------------------------------------------------------- PART 1 ---------------
md(r"""
## Part 1 — Head-to-head against mmCSM-PPI

mmCSM-PPI (Rodrigues, Pires & Ascher, *Nucleic Acids Research* 49:W417–W424, 2021) is the
established predictor for multiple-point mutations. Its authors published a blind test of
595 mutations over 68 complexes together with the predictions of their own model and of
FoldX and Discovery Studio. **Those released predictions are what we score against, so
nothing here is a reimplementation of anyone else's method.**

Our model predicts 586 of the 595 rows; the nine it misses are on six complexes for which
no Boltz-2 features exist. Every method is scored **on those same 586 rows**. mmCSM-PPI
reaches 0.702 on this subset against the 0.687 it scores on all 595 — scoring it on its
full set while we take a subset would flatter us, so we do not.

Labels and predictions in this part are in **kcal/mol**.
""")

code(r'''
print(f"mmCSM-PPI blind test — {len(joined)} mutations, {joined.pdb.nunique()} complexes, "
      f"ΔΔG in kcal/mol\n")
print(blind_table.to_string(formatters={
    "Pearson": lambda v: f"{v:+.3f}", "Spearman": lambda v: f"{v:+.3f}",
    "RMSE": lambda v: f"{v:.3f}", "MAE": lambda v: f"{v:.3f}"}))

d, lo, hi, clears = BLIND_P
print(f"\nOurs minus mmCSM-PPI, paired over the same {joined.pdb.nunique()} complexes:")
print(f"  Pearson   {d:+.3f}  [{lo:+.3f}, {hi:+.3f}]   {'clears zero' if clears else 'spans zero'}")
print(f"  Spearman  {BLIND_S[0]:+.3f}  [{BLIND_S[1]:+.3f}, {BLIND_S[2]:+.3f}]")
r_them, r_us = blind_table.loc["mmCSM-PPI","RMSE"], blind_table.loc["Boltz block ridge (ours)","RMSE"]
print(f"  RMSE      {r_them:.3f} → {r_us:.3f} kcal/mol, a {100*(1-r_us/r_them):.0f}% reduction")
''')

md(r"""
> **On the Discovery Studio row.** Its released predictions are anti-correlated with
> experiment as the file gives them. Negating them reproduces the published +0.390
> exactly, so the paper's figures are computed on negated values. Which side carries the
> sign error cannot be settled from these files, so the column is printed as released.
""")

code(r'''
fig, ax = plt.subplots(figsize=(10.5, 4.3))
names = list(blind_table.index)[::-1]
for i, nm in enumerate(names):
    r = blind_table.loc[nm, "Pearson"]
    lo_, hi_ = (float(v) for v in blind_table.loc[nm, "95% CI"].strip("[]").split(","))
    is_ours = "ours" in nm; colour = OURS if is_ours else MUTED
    ax.plot([lo_, hi_], [i, i], color=colour, lw=2.0, solid_capstyle="round", zorder=2)
    ax.plot([r], [i], "o", ms=11, color=colour, mec="white", mew=1.6, zorder=3)
    ax.text(hi_+0.04, i, f"{r:+.3f}", va="center", ha="left", color=INK, fontsize=12,
            fontweight="bold" if is_ours else "normal")
ax.axvline(0, color="#d8d8d8", lw=1.2, zorder=1)
ax.set_yticks(range(len(names)), names, fontsize=11.5); ax.set_xlim(-0.75, 1.15)
ax.set_xlabel("Pearson r against experiment  (95% CI over complexes)")
ax.set_title(f"Accuracy on mmCSM-PPI's published blind test\n{len(joined)} mutations, "
             f"{joined.pdb.nunique()} complexes, identical rows for every method", color=INK)
ax.xaxis.grid(True); ax.set_axisbelow(True); plt.show()

# Two panels rather than one overlay: plotted together, whichever series is drawn second
# hides the other.
fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), sharex=True, sharey=True,
                         gridspec_kw={"wspace": 0.14})
lim = (min(y.min(), joined.prediction.min(), joined["mmCSM-PPI"].min())-0.6,
       max(y.max(), joined.prediction.max(), joined["mmCSM-PPI"].max())+0.6)
for ax, (nm, pred, colour) in zip(axes, [
        ("Boltz block ridge (ours)", joined.prediction.values, OURS),
        ("mmCSM-PPI", joined["mmCSM-PPI"].values, OTHER)]):
    ax.plot(lim, lim, color="#c8c8c8", lw=1.2, ls="--", zorder=1)
    ax.scatter(y, pred, s=36, color=colour, alpha=0.62, linewidths=0.7,
               edgecolors="white", zorder=2)
    s_ = scores(pred, y)
    ax.set_title(f"{nm}\nr = {s_['pearson']:+.3f}   RMSE {s_['rmse']:.2f} kcal/mol", color=INK)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal")
    ax.set_xlabel("measured ΔΔG  (kcal/mol)"); ax.grid(True); ax.set_axisbelow(True)
axes[0].set_ylabel("predicted ΔΔG  (kcal/mol)")
fig.suptitle("Predicted against measured, same 586 mutations — the dashed line is perfect "
             "prediction", x=0.085, ha="left", fontsize=13, color=SUBTLE, y=1.04)
plt.show()
''')

# ---------------------------------------------------------------- PART 2 ---------------
md(r"""
## Part 2 — What the win is, and what it is not

This is the part to read before quoting Part 1 anywhere.

The blind set is separated from the training set **by mutation count**: two or three point
mutations train, four or more test. The paper calls it "a non-redundant blind test at
mutation level", which is exactly accurate and easy to read as more than it says. At the
level of the *complex* the two sides are not independent.

Family membership below is the 99%-identity clustering in `data/families_0.99.json`;
training membership is the `*` marking in `data/blind_complexes.txt`. Both were computed
in Block 0 from those files, not copied from the write-up.
""")

code(r'''
print("The margin against mmCSM-PPI, graded by what the training set actually contained")
print("(Pearson; the last two rows use 99% chain identity)\n")
print(ladder.to_string(index=False, formatters={
    "mmCSM-PPI": lambda v: f"{v:+.3f}", "ours": lambda v: f"{v:+.3f}",
    "difference": lambda v: f"{v:+.3f}"}))
n_tr = len(joined[joined.pdb.isin(trained)])
print(f"\n{n_tr} of {len(joined)} test rows ({100*n_tr/len(joined):.0f}%) sit on a complex "
      f"the released training set contains.")
''')

md(r"""
mmCSM-PPI trained under exactly this condition, so on the paper's own protocol the
comparison is fair — but **no row above the last is a test of generalisation** to an
unseen protein.

The last row runs the other way, and it is the one to be careful with for two separate
reasons. It is 19 rows over 7 complexes with an interval 1.5 wide — far too little to
conclude anything from, which is why the question is put directly below instead. And
**neither model predicts anything there**: mmCSM-PPI reaches r = +0.31 and ours −0.08,
against +0.67 to +0.88 on every row above. A difference of −0.388 between two numbers
that close to zero is not a difference between two working models, so the figure shows
both panels — where each model lands, and the gap between them.

**That row is deliberately left without a verdict.** Its seven complexes were not assembled
to test transfer to a new protein. They are what remained after filtering someone else's
blind set — the one built by splitting on mutation count — and five of the seven contribute
a single row each. The row reports what it measured and stops there.

<details>
<summary>Why our number is negative there, and what was checked</summary>

**First, how different those seven complexes really are.** The 99% threshold only says
no near-identical chain is in training; it does not say the protein is new. So the
identity was measured directly, against every training complex
(`mmcsm-ppi/identity_to_training.py`, committed result in `data/identity_to_training.json`):

| complex | closest training complex | identity |
|---|---|---|
| 1AK4 | 2G2U | 35.9% |
| 3M63 | 2OOB | 35.5% |
| 1QAB | 1C4Z | 32.8% |
| 1YCS | 4RS1 | 32.1% |
| 3U82, 4MYW | 1DAN | 31.6% |
| **1XXM** | **1JTG** | **98.9%** |

Six of the seven are genuinely different proteins, so the row is named correctly. The
seventh, 1XXM, is a near-duplicate that passed only because the cut is at 99%. Dropping
it — which is what the repository's 95% clustering does — leaves 18 rows over 6 complexes
and changes the difference to **−0.193 [−1.445, +0.048]**, an interval that spans zero,
with mmCSM-PPI at r = −0.010. The pre-registered 99% figure is kept as the headline and
this is reported beside it, rather than the threshold being swapped for the one that
reads better.

The same measurement undercuts the row above it: of the ten complexes in *the PDB entry
is new* that are not in this row, **all ten are 100% identical in sequence to a training
complex**. A different accession, the same protein. That rung is not a test of
generalisation either.

The predictions themselves are sound. Over all 586 blind rows the fitted slope of measured
on predicted is +1.07 with RMSE 1.436, the lowest of the four methods, so there is no sign
error, no unit error and no mismatched join. On the 19 rows in question our RMSE is **1.075
against mmCSM-PPI's 1.475**, FoldX's 4.307 and Discovery Studio's 2.913, and our bias is
+0.02 where mmCSM-PPI's is −0.90. By error, we are the most accurate of the four here.

That is not a rebuttal, because **predicting a flat zero for all 19 rows scores RMSE 0.894
— better than every method including ours.** Fourteen of the nineteen measurements are
smaller than 1 kcal/mol. There is almost nothing to predict, which is the real reason the
row cannot settle anything.

Where the sign comes from: 14 of the 19 rows are two complexes, and the other five
complexes contribute one row each. On the 14, ours is +0.143 and mmCSM-PPI's +0.100. The
pooled figure turns negative on the five single-row complexes, where a Pearson r over five
points is a comparison between five proteins rather than a measure of either model.
One of the two multi-row complexes, 1YCS, is five variants that share the same four
substitutions and span 0.69 kcal/mol in total — below what the experiment resolves.

The mechanism is ridge shrinkage, and it is working as designed. Off the training
distribution the fit pulls toward the mean: our predictions here have sd 0.552 against the
labels' 0.912. A model that shrinks when it has no evidence keeps its accuracy and loses
its correlation. That is the preferable failure, but it is a failure, and it is why the
question is answered below on 34 families instead of inferred from seven.

</details>
""")

code(r'''
# Two panels on purpose. A difference alone is misleading in both directions: it makes
# a gap between two good numbers look like a gap between a good model and a bad one,
# and a gap between two useless numbers look like a defeat. The left panel is where each
# model actually lands; the right is the paired difference with its interval.
levels = list(zip(ladder["mmCSM-PPI"], ladder["ours"]))
R = list(zip(forest, levels))[::-1]
LO, HI = -0.62, 0.42          # the right axis the three informative rows need

fig, (axL, axR) = plt.subplots(1, 2, figsize=(12.6, 4.6), sharey=True,
                               gridspec_kw={"width_ratios": [1.25, 1.0], "wspace": 0.30})

for i, ((label, d, lo, hi, verd, n, nc), (mm, ours)) in enumerate(R):
    axL.plot([mm, ours], [i, i], color="#cfcfcf", lw=2.0, solid_capstyle="round", zorder=2)
    axL.plot([mm], [i], "o", ms=10, color=OTHER, mec="white", mew=1.5, zorder=3)
    axL.plot([ours], [i], "o", ms=10, color=OURS, mec="white", mew=1.5, zorder=3)
axL.axvline(0, color="#9c9c9c", lw=1.4, zorder=1)
axL.axhline(0.5, color="#e0e0e0", lw=1.0, ls=(0, (4, 4)), zorder=1)
axL.set_xlim(-0.25, 1.0); axL.set_ylim(-0.6, len(R) - 0.4)
axL.set_yticks(range(len(R)), [f"{f[0]}\n{f[5]} rows, {f[6]} complexes" for f, _ in R],
               fontsize=11)
axL.set_xlabel("Pearson r against the measured ΔΔG")
axL.set_title("Where each model lands", color=INK)
axL.xaxis.grid(True); axL.set_axisbelow(True)
axL.plot([], [], "o", ms=9, color=OURS, label="ours")
axL.plot([], [], "o", ms=9, color=OTHER, label="mmCSM-PPI")
axL.legend(loc="upper left", ncol=2, handletextpad=0.3, columnspacing=1.2)

gut = axR.get_yaxis_transform()          # x in axes fraction, y in data: a label gutter
for i, ((label, d, lo, hi, verd, n, nc), _) in enumerate(R):
    favours_us = verd == "favours us"
    colour = OURS if favours_us else MUTED
    clipped = lo < LO
    axR.plot([max(lo, LO + 0.012), hi], [i, i], color=colour, lw=2.0,
             solid_capstyle="round", zorder=2)
    if clipped:
        axR.plot([LO + 0.012], [i], marker="<", ms=7, color=colour, zorder=3)
    axR.plot([d], [i], "o", ms=5.5 + 7.0 * (n / len(joined)) ** 0.5, color=colour,
             mec="white", mew=1.6, zorder=3)
    axR.text(1.03, i, f"{d:+.3f}", transform=gut, va="center", ha="left", color=INK,
             fontsize=11.5, fontweight="bold" if favours_us else "normal")
    sub = ("no verdict; see below" if not verd else
           "" if favours_us else "spans zero")
    if sub:
        axR.text(1.03, i - 0.30, sub, transform=gut, va="center", ha="left",
                 color=SUBTLE, fontsize=9.5)
axR.axhline(0.5, color="#e0e0e0", lw=1.0, ls=(0, (4, 4)), zorder=1)
axR.axvline(0, color="#9c9c9c", lw=1.4, zorder=1)
axR.set_xlim(LO, HI)
axR.set_xlabel("ours minus mmCSM-PPI, paired over complexes")
axR.set_title("The difference, with a 95% interval", color=INK)
axR.xaxis.grid(True); axR.set_axisbelow(True); axR.tick_params(left=False)

fig.suptitle("The margin shrinks as the test gets stricter \N{EM DASH} and on the bottom "
             "row neither model predicts anything", x=0.005, ha="left", fontsize=13.5,
             y=1.06, color=INK)
fig.text(0.005, -0.04,
         "Right panel: dot area is the number of rows, and the axis is cut at "
         "\N{MINUS SIGN}0.6 so the rows above stay readable; the bottom interval runs "
         f"off it, to {forest[-1][2]:.2f}.".replace("-", "\N{MINUS SIGN}") +
         "\nRead the two panels together: a difference between two numbers near zero, as "
         "on the bottom row, is not a difference between two models that work.",
         fontsize=10, color=SUBTLE, va="top")
plt.show()
''')

md(r"""
### Tested directly: refit with the family held out

The last row of that table has 19 rows over 7 complexes and an interval 1.5 wide, which is
too little to conclude anything from. So the question was put directly instead of inferred
from a subset: for each of the 34 families, refit on every training row **outside** that
family, predict that family's blind rows, and pool the 34 held-out blocks.

One asymmetry qualifies every number below. **mmCSM-PPI's published predictions come from
a model trained on the full training set, which contains the family being held out. Ours
is denied it.** The comparison handicaps our model by exactly the quantity under test.
""")

code(r'''
best, mm = lofo["arms"]["A"], lofo["mmCSM_same_rows"]
print(f"Leave-one-family-out over {lofo['families']} families, {lofo['rows']} rows\n")
print(pd.DataFrame([
    {"model": "mmCSM-PPI  (saw every held-out family)",
     **{k: mm[k] for k in ("pearson","spearman","rmse","mae")}},
    {"model": "ours, family-grouped selection (denied it)",
     **{k: best["metrics"][k] for k in ("pearson","spearman","rmse","mae")}},
]).set_index("model").to_string(formatters={
    "pearson": lambda v: f"{v:+.3f}", "spearman": lambda v: f"{v:+.3f}",
    "rmse": lambda v: f"{v:.3f}", "mae": lambda v: f"{v:.3f}"}))
for metric in ("pearson", "spearman"):
    d, lo, hi = best["paired_vs_mmCSM"][metric]
    print(f"\nours minus mmCSM-PPI, {metric:9s} {d:+.3f}  [{lo:+.3f}, {hi:+.3f}]  "
          f"{'clears zero' if (lo>0 or hi<0) else 'spans zero'}")
''')

md(r"""
**Undetermined, not a loss** — and undetermined in our disfavour by design. Our Pearson
falls from 0.865 to 0.555 once the family is held out, which is the honest measure of how
much of Part 1 was earned on complexes the model had already seen. On rank correlation the
handicapped model is level with an mmCSM-PPI that saw the family.

Neither model has been shown to transfer to a new protein family, because the data to test
that does not exist in these files: only 7 of the 68 blind complexes are a family the
training set never saw. A cohort built for that question is the open problem, and it is the
same open problem for the established model.
""")

# ---------------------------------------------------------------- PART 3 ---------------
md(r"""
## Part 3 — What is actually doing the work

The second half of the project asks a different question, on the SKEMPI cohort — 5,731
variants, 72% of them a single substitution and the rest up to 27 at once: **is the
trained network needed at all?**

The published PreFold-dG model reads frozen Boltz-2 representations with a
58.4M-parameter head. We replace that head with a closed-form ridge — one matrix
factorisation per fold, no seed, no epochs, no early stopping — on the same features, the
same cohort and the same folds, refitted from scratch under each split it is scored on.

| split | how it groups | leakage |
|---|---|---|
| `rdenet` | by PDB id — what this field uses | 56% of test complexes have a near-identical relative in training |
| `hom99` | ours: 99% chain identity, 127 groups | not measured |
| `holdoutprot` | the SKEMPI curators' own `Hold_out_proteins` column, 159 groups | 0% |

**The result is the difference, not the score.** A single score carries about ±0.02 of
penalty-selection noise — three nominally identical runs chose three different penalties —
while the paired difference does not.

**Labels here are not energies.** `y` is log10(Kd mutant) − log10(Kd wild type); multiply
by 1.364 for kcal/mol. Correlations are unaffected. Parts 1 and 2 are a different dataset,
already in energy units.
""")

code(r'''
print(f"Per-structure Pearson: a correlation inside each complex, averaged over the "
      f"{CMP['holdoutprot']['n_complexes_scored']}\ncomplexes carrying at least ten "
      f"variants. {CMP['holdoutprot']['n_variants']:,} variants, three folds.\n")
print(skempi.to_string(formatters={
    "ours (295,040 feat.)": lambda v: f"{v:+.4f}", "head (58.4M param.)": lambda v: f"{v:+.4f}",
    "ours − head": lambda v: f"{v:+.4f}", "pair block (128 feat.)": lambda v: f"{v:+.4f}",
    "α ours": lambda v: f"{v:g}", "α pair block": lambda v: f"{v:g}"}))
print("\nThe head's three seeds, scored individually:")
for s in PINNED:
    per = ", ".join(f"seed {k}: {v:.4f}" for k, v in CMP[s]["head_per_seed_pcc"].items())
    print(f"  {s:12s} {per}   ensemble {CMP[s]['head_ensemble']['per_structure_pcc']:.4f}")
''')

md(r"""
**Two readings, and the second is the stronger one.**

**1.** On `rdenet`, the split this field uses, our closed-form model and the
58.4M-parameter head are level. Control for homology and we are ahead by +0.068 and
+0.055, both intervals clear of zero. Both models lose accuracy under the controlled
splits — the problem is the split, not one model — but the head loses twice as much.

**2.** The last column is 128 features; our main column is 295,040. On both controlled
splits the 128 do everything the 295,040 do.

Each of those two columns is reported at **its own** penalty, which is why the table
prints two. They are different models and their penalty curves peak in different places —
α 100 and 562 for the 128, α 31.6 and 10 for the 295,040 — so holding one number across
both would handicap whichever model it suits less. Checking the 128 at the main column's
penalty gives 0.5765 on `hom99` and 0.5363 on `holdoutprot`, and that second figure is
not a fair reading of it. On `hom99` and `holdoutprot` the penalty quoted for the main
column is also its own best; on `rdenet` it is deliberately not, as the note below the
table explains. Removing the two 147,456-wide sequence blocks
costs 0.038 on the leaked split and nothing measurable on either controlled one: those
blocks help only when a close relative of the test complex sits in training, which is
retrieval of a known answer rather than a model of the interaction.

<details>
<summary>What else was tried, and did not help</summary>

Head capacity from 0.1M to 58.4M parameters, a nonlinear head, ESM-2 as an extra block,
and richer inputs from the saved Boltz traces were each tested against a paired interval.
None of them helped. What limits accuracy here is how strictly the data is split and what
the representation contains — not the size of the model. `RESULTS.md` has each of them.

</details>
""")

code(r'''
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6),
                         gridspec_kw={"width_ratios": [1, 1.1], "wspace": 0.26})
ax = axes[0]
for i, split in enumerate(list(PINNED)[::-1]):
    d = skempi.loc[split, "ours − head"]
    lo, hi = (float(v) for v in skempi.loc[split, "95% CI"].strip("[]").split(","))
    clears = skempi.loc[split, ""] == "clears zero"; colour = OURS if clears else MUTED
    ax.plot([lo, hi], [i, i], color=colour, lw=2.0, solid_capstyle="round", zorder=2)
    ax.plot([d], [i], "o", ms=11, color=colour, mec="white", mew=1.6, zorder=3)
    ax.text(hi+0.006, i, f"{d:+.4f}" + ("" if clears else "   n.s."), va="center", ha="left",
            color=INK, fontsize=11.5, fontweight="bold" if clears else "normal")
ax.axvline(0, color="#9c9c9c", lw=1.4, zorder=1)
ax.set_yticks(range(3), [{"rdenet": "rdenet\nby PDB id (56% leakage)",
                          "hom99": "hom99\n99% chain identity",
                          "holdoutprot": "holdoutprot\nSKEMPI's own groups (0%)"}[s]
                         for s in list(PINNED)[::-1]], fontsize=11)
ax.set_xlim(-0.035, 0.155)
ax.set_xlabel("our per-structure PCC minus the trained head's")
ax.set_title("A closed-form ridge against a 58.4M-parameter head\nsame features, same "
             "folds, refitted under each split", color=INK)
ax.xaxis.grid(True); ax.set_axisbelow(True)

ax = axes[1]
curve = CMP["holdoutprot"]
alphas = [p["alpha"] for p in curve["penalty_curve"]]
pccs = [p["reader_per_structure_pcc"] for p in curve["penalty_curve"]]
head = curve["head_ensemble"]["per_structure_pcc"]
ax.plot(alphas, pccs, "-o", color=OURS, ms=6, mec="white", mew=1.2, label="ours, by penalty")
ax.axhline(head, color=OTHER, lw=2.0, ls="--", label="trained head (ensemble)")
pin = min(curve["penalty_curve"], key=lambda p: abs(p["alpha"]-PINNED["holdoutprot"]))
ax.plot([pin["alpha"]], [pin["reader_per_structure_pcc"]], "o", ms=13, mfc="none",
        mec=OURS, mew=2.2, zorder=4)
ax.annotate(f"the value quoted\nα = {pin['alpha']:g}, {pin['reader_per_structure_pcc']:.4f}",
            xy=(pin["alpha"], pin["reader_per_structure_pcc"]), xytext=(0.30, 0.30),
            textcoords="axes fraction", fontsize=11, color=SUBTLE,
            arrowprops=dict(arrowstyle="-", color="#c8c8c8", lw=1.2))
ax.text(alphas[1], head-0.016, f"trained head  {head:.4f}", color=OTHER, fontsize=11.5)
ax.set_xscale("log"); ax.set_xlabel("ridge penalty α  (log scale)")
ax.set_ylabel("per-structure PCC")
ax.set_title("Why the difference is the result, not the score\nholdoutprot: the top of the "
             "curve is flat, so α selection adds noise", color=INK)
ax.grid(True); ax.set_axisbelow(True); ax.legend(loc="lower center"); plt.show()
''')

# ---------------------------------------------------------------- PART 4 ---------------
md(r"""
## Part 4 — Run the model, now

Everything above reads numbers computed earlier. This cell **fits the model in front of
you** and checks that it lands on the committed value.

It is honest to show, because the model is closed form: standardise each block on the
training rows, form the kernel, solve one linear system per fold. There is no seed, no
epoch count and no early stopping, so the same input and penalty return the same answer
every time — which is why a live fit is a check and not a demonstration of luck.

It takes five to fifteen seconds per split. It uses `prefold_probe`, the repository's own
code, rather than a reimplementation, and `pair_block.npz` — the 128 numbers per variant
that *are* the model's input, 2.7 MB for the entire cohort.

That file ships with the repository, so this runs on a fresh clone. The predictions
Part 5 plots came from exactly this fit.
""")

code(r'''
from prefold_probe.evaluate import per_structure_pcc
from prefold_probe.reader import _block_gram
from prefold_probe.splits import load_split

SPLITS_TO_FIT = ["holdoutprot"]        # add "hom99", "rdenet" for all three (~5 s each)

if not CACHE.exists():
    print(f"""pair_block.npz is not here, so this part is skipped. Nothing else needs it.

It ships with this repository and Block 0 fetches it, so reaching this message means a
partial checkout or a failed download. Re-clone, or rebuild it from the PreFold-dG
authors' pickles (6.8 GB, zenodo.org/records/20236663):

    python pair_block.py --pickles <dir>

Everything else in this notebook runs without it, including our out-of-fold predictions
in Part 5 -- which were produced by exactly the fit this cell performs.""")
else:
  cache = np.load(CACHE, allow_pickle=True)
  wz, y_all, pdbs_all, muts_all = cache["wz"], cache["y"], cache["pdbs"], cache["mut_ids"]
  print(f"{wz.shape[0]:,} variants x {wz.shape[1]} features"
        f"   ({wz.nbytes/1024**2:.1f} MB in memory)\n")

  LIVE = {}
  for split in SPLITS_TO_FIT:
      alpha = READER_META[split]["alpha"]
      t0 = time.time()
      folds_all = load_split(split, pdbs_all); keep = folds_all >= 0
      X, yy, pdbs, folds = wz[keep], y_all[keep], pdbs_all[keep], folds_all[keep]
      oof = np.zeros_like(yy)
      for f in sorted(set(folds)):
          te = folds == f; tr = ~te
          K = _block_gram(X, tr)                      # standardise on train, Gram, / width
          Ktr = K[np.ix_(tr, tr)]; mu = yy[tr].mean()
          c = cho_factor(Ktr + alpha*np.eye(Ktr.shape[0]), lower=True)
          oof[te] = K[np.ix_(te, tr)] @ cho_solve(c, yy[tr]-mu) + mu
          print(f"  fold {f}: fitted on {tr.sum():,} variants, predicted {te.sum():,}")
      pcc, n = per_structure_pcc(oof, yy, pdbs)
      LIVE[split] = pd.DataFrame({"pdb": pdbs, "true_ddg": yy, "pred_ddg": oof})
      committed = pair_block[split]["best"]["per_structure_pcc"]
      print(f"\n  {split}: per-structure PCC {pcc:.6f} over {n} complexes, "
            f"{time.time()-t0:.1f} s")
      print(f"  committed in pair_block_scores.json: {committed:.6f}")
      print(f"  difference: {abs(pcc-committed):.2e}   "
            f"{'MATCH' if abs(pcc-committed) < 1e-9 else 'DOES NOT MATCH'}\n")
''')

# ---------------------------------------------------------------- PART 5 ---------------
md(r"""
## Part 5 — A worked example: one complex at a time

The tables above are averages over complexes. This is what a single complex looks like.

Set `COMPLEX` to any PDB id in the cohort and re-run the cell. The blind-set panel is in
**kcal/mol** and compares us against mmCSM-PPI on the same mutations; the SKEMPI panel is
in label units and compares us against the trained head.

**What this cannot do.** It cannot predict a mutation that is not in the cohort. Every
prediction needs the Boltz-2 representation of that exact mutant complex, which means
folding it first — hours on a GPU, and the step this project does not repeat. The cohort
here is 5,731 SKEMPI variants and 586 blind-set mutations, all folded in advance.
""")

code(r'''
# The default is simply the complex carrying the most variants, not the one we score
# best on. The cell below lists the complexes where the trained head beats us, so a
# reviewer can type one of those in and look at it instead.
COMPLEX = "3SGB"
SPLIT   = "holdoutprot"

sk = READER[f"reader_{SPLIT}"]
hd = HEAD_ENS[SPLIT]                             # the 3-seed ensemble, as in Part 3
print(f"SKEMPI complexes with the most variants:  "
      f"{', '.join(sk.pdb.value_counts().head(8).index)}")
print(f"blind-set complexes:                      "
      f"{', '.join(sorted(joined.pdb.str.upper().unique())[:10])} …\n")

sub_sk = sk[sk.pdb.str.upper() == COMPLEX.upper()].merge(
    hd[["mut_id", "pred_ddg"]].rename(columns={"pred_ddg": "head_ddg"}), on="mut_id")
sub_bl = joined[joined.pdb.str.upper() == COMPLEX.upper()]

if len(sub_sk):
    r_us = stats.pearsonr(sub_sk.pred_ddg, sub_sk.true_ddg)[0]
    r_hd = stats.pearsonr(sub_sk.head_ddg, sub_sk.true_ddg)[0]
    n_single = (show_src := sub_sk.mut_id.str.rsplit("_", n=1).str[-1]).str.count(",").eq(0).sum()
    print(f"{COMPLEX} in SKEMPI ({SPLIT}): {len(sub_sk)} variants out of fold "
          f"({n_single} single substitutions, {len(sub_sk)-n_single} multiple)")
    print(f"  ours r = {r_us:+.3f}    trained head r = {r_hd:+.3f}\n")
    show = sub_sk.copy()
    _m = show.mut_id.str.rsplit("_", n=1).str[-1]
    show["mutation"] = np.where(_m.str.len() > 26,
                                _m.str.slice(0, 23) + "…", _m)   # keep the table narrow
    show["measured (kcal/mol)"] = show.true_ddg * KCAL
    show["ours (kcal/mol)"]     = show.pred_ddg * KCAL
    show["head (kcal/mol)"]     = show.head_ddg * KCAL
    show = show.sort_values("measured (kcal/mol)", ascending=False)
    print("  most destabilising mutations by measurement:")
    print(show[["mutation","measured (kcal/mol)","ours (kcal/mol)","head (kcal/mol)"]]
          .head(8).to_string(index=False, float_format=lambda v: f"{v:+.2f}"))
else:
    print(f"{COMPLEX} is not in the SKEMPI cohort.")

# Where the trained head does better than we do -- offered rather than left to be found.
_both = sk.merge(hd[["mut_id", "pred_ddg"]].rename(columns={"pred_ddg": "head_ddg"}),
                 on="mut_id")
_cmp = []
for p_, g_ in _both.groupby("pdb"):
    if len(g_) >= MIN_GROUP:
        _cmp.append((p_, len(g_), stats.pearsonr(g_.pred_ddg, g_.true_ddg)[0],
                     stats.pearsonr(g_.head_ddg, g_.true_ddg)[0]))
# "head" would shadow DataFrame.head, so the column is named head_r.
_cmp = pd.DataFrame(_cmp, columns=["pdb", "n", "ours", "head_r"])
_worse = _cmp.assign(gap=_cmp.ours - _cmp.head_r).nsmallest(5, "gap")
print(f"\n  we win on {(_cmp.ours > _cmp.head_r).sum()} of {len(_cmp)} complexes; "
      f"median within-complex r is {_cmp.ours.median():.3f} against "
      f"{_cmp.head_r.median():.3f}.")
print("  the five where the trained head beats us by the most — set COMPLEX to any:")
print(_worse[["pdb", "n", "ours", "head_r", "gap"]].to_string(
      index=False, float_format=lambda v: f"{v:+.3f}"))

fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0), gridspec_kw={"wspace": 0.28})
ax = axes[0]
if len(sub_bl):
    lim = (min(sub_bl.experimental_ddg.min(), sub_bl.prediction.min(),
               sub_bl["mmCSM-PPI"].min())-1, max(sub_bl.experimental_ddg.max(),
               sub_bl.prediction.max(), sub_bl["mmCSM-PPI"].max())+1)
    ax.plot(lim, lim, color="#c8c8c8", lw=1.2, ls="--", zorder=1)
    ax.scatter(sub_bl.experimental_ddg, sub_bl["mmCSM-PPI"], s=90, color=OTHER, alpha=0.75,
               linewidths=1.0, edgecolors="white", label="mmCSM-PPI", zorder=2)
    ax.scatter(sub_bl.experimental_ddg, sub_bl.prediction, s=90, color=OURS, alpha=0.85,
               linewidths=1.0, edgecolors="white", label="ours", zorder=3)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal"); ax.legend(loc="lower right")
    ax.set_title(f"{COMPLEX.upper()} — mmCSM-PPI blind set\n{len(sub_bl)} multi-point "
                 f"mutations, kcal/mol", color=INK)
else:
    ax.set_title(f"{COMPLEX.upper()} is not in the blind set", color=SUBTLE)
ax.set_xlabel("measured ΔΔG  (kcal/mol)"); ax.set_ylabel("predicted ΔΔG  (kcal/mol)")
ax.grid(True); ax.set_axisbelow(True)

ax = axes[1]
if len(sub_sk):
    lim = (min(sub_sk.true_ddg.min(), sub_sk.pred_ddg.min(), sub_sk.head_ddg.min())-0.5,
           max(sub_sk.true_ddg.max(), sub_sk.pred_ddg.max(), sub_sk.head_ddg.max())+0.5)
    ax.plot(lim, lim, color="#c8c8c8", lw=1.2, ls="--", zorder=1)
    ax.scatter(sub_sk.true_ddg, sub_sk.head_ddg, s=70, color=OTHER, alpha=0.7,
               linewidths=0.9, edgecolors="white", label=f"trained head  r={r_hd:+.3f}", zorder=2)
    ax.scatter(sub_sk.true_ddg, sub_sk.pred_ddg, s=70, color=OURS, alpha=0.85,
               linewidths=0.9, edgecolors="white", label=f"ours  r={r_us:+.3f}", zorder=3)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal"); ax.legend(loc="lower right")
    ax.set_title(f"{COMPLEX.upper()} — SKEMPI, {SPLIT}\n{len(sub_sk)} variants, "
                 f"out of fold", color=INK)
ax.set_xlabel("measured  (log10 Kd ratio)"); ax.set_ylabel("predicted  (log10 Kd ratio)")
ax.grid(True); ax.set_axisbelow(True)
plt.show()
''')

code(r'''
# How the headline metric is built: one correlation per complex, then averaged.
per_us   = per_complex_r(READER[f"reader_{SPLIT}"])
per_head = per_complex_r(HEAD_ENS[SPLIT])
shared   = sorted(set(per_us) & set(per_head))
print(f"{len(shared)} complexes carry at least {MIN_GROUP} variants and are scored.")
print(f"  ours        mean within-complex r = {np.mean([per_us[p] for p in shared]):.4f}")
print(f"  trained head (3-seed ensemble)     = {np.mean([per_head[p] for p in shared]):.4f}")
print(f"  committed for this split: ours {READER_META[SPLIT]['per_structure_pcc']:.4f}, "
      f"head {CMP[SPLIT]['head_ensemble']['per_structure_pcc']:.4f}")

order = sorted(shared, key=lambda p: per_us[p])
fig, ax = plt.subplots(figsize=(13, 4.6))
xs = np.arange(len(order))
ax.bar(xs-0.21, [per_head[p] for p in order], width=0.42, color=OTHER, linewidth=0,
       label="trained head, 58.4M parameters")
ax.bar(xs+0.21, [per_us[p]   for p in order], width=0.42, color=OURS, linewidth=0,
       label="ours, 128 features")
ax.axhline(0, color="#9c9c9c", lw=1.2)
ax.set_xlim(-0.8, len(order)-0.2); ax.set_xticks([])
ax.set_xlabel(f"{len(order)} complexes, sorted by our correlation")
ax.set_ylabel("Pearson r within one complex")
ax.set_title(f"Every complex the metric averages — {SPLIT}, out of fold\n"
             f"the reported number is the mean of one of these bars per complex", color=INK)
ax.yaxis.grid(True); ax.set_axisbelow(True); ax.legend(loc="lower right"); plt.show()
''')

md(r"""
## What to say about this, and what not to

**The claim that holds.** On mmCSM-PPI's own published protocol, scored on identical rows
against the predictions its authors released, our model improves Pearson by +0.163,
95% CI [+0.06, +0.35], and cuts RMSE by 30%, from 2.04 to 1.44 kcal/mol. The protocol was
built by the authors of the established method to measure exactly this, and the interval
clears zero.

**The claim that does not.** That the model generalises to a new protein. Refitted with
the family held out it falls to 0.555 Pearson, and on the handful of blind complexes whose
family is genuinely new, both models fail. This is not a defect peculiar to our model; it
is the state of the field, and the cohort needed to measure it does not yet exist.

**The result that may matter most.** 128 of the 295,040 features carry the signal, and a
closed-form ridge on them is not beaten by a 58.4M-parameter trained head on the same
inputs — now in three separate cohorts. The accuracy comes from the Boltz-2
representation, not from the network that reads it. A survey of this literature turned up
no paper reporting a linear baseline as a control, which is why the point is worth making.

None of this is a flaw in one paper. The PreFold-dG authors were careful by the standards
of this literature — they excluded nine HER2-homologous entries by Smith-Waterman before
their external test, which other work on the same test set does not do.

### Reproducing what Block 0 loads

Part 4 refits the 128-feature model from `pair_block.npz` in seconds. Rebuilding that
cache, and refitting the full 295,040-feature reader, needs the 6.8 GB pickles from the
authors' release at [zenodo.org/records/20236663](https://zenodo.org/records/20236663):

```bash
pip install -e .
python pair_block.py --pickles <dir>                      # rebuilds pair_block.npz
python reproduce.py --pickles <dir> --split holdoutprot --verify-digest
python compare.py   --pickles <dir> --split holdoutprot
```

Confirmed on 2026-11-19: a fresh run reproduced the committed curve to within 3e-12 at all
13 penalties, and the 128-feature path to within 2.7e-13 at all 37.

To score any other predictor against mmCSM-PPI on these same rows, no features needed —
hand the harness a CSV of `pdb, mutations, prediction`:

```bash
cd mmcsm-ppi
python compare.py --release data/release --predictions mine.csv --name "my model"
```

### Where the full record is

| | |
|---|---|
| `README.md` | the five findings, in brief |
| `RESULTS.md` | every experiment in the order it was run, including the ones withdrawn |
| `docs/FAMILY_SPLIT.md` | the similarity-controlled comparison in full |
| `docs/PAIR_BLOCK.md` | inside the 128 features: four directions are enough |
| `docs/SELECTION.md` | how the penalty is chosen, and the two things that are not settled |
| `docs/PROVENANCE.md` | which files every number is fitted on, with hashes |
| `VERIFICATION.md` | what is checked before a number here is believed |
| `reader_predictions/` | our per-variant predictions, and the penalty each reproduces |
| `mmcsm-ppi/README.md` | the benchmark harness, its two traps, and what it does not claim |
""")

# Colab renders a leading #@title as a form: the cell shows the title and nothing else
# until it is clicked. Jupyter treats the line as an ordinary comment, so the notebook is
# unchanged outside Colab. Plumbing and plotting are folded away; Part 4's fit is not,
# because that is the code a reviewer is meant to read.
TITLES = [
    ('Block 0 — preparation: fetch every input, verify it, compute every number', 'form'),
    ('Part 1 — the blind-test table', 'form'),
    ('Part 1 — figures', 'form'),
    ('Part 2 — the margin, graded by how strict the test is', 'form'),
    ('Part 2 — figure', 'form'),
    ('Part 2 — refit with the family held out', 'form'),
    ('Part 3 — the three-split table', 'form'),
    ('Part 3 — figures', 'form'),
    ('Part 4 — fit the model now  (code left visible on purpose)', 'both'),
    ('Part 5 — one complex at a time: set COMPLEX and re-run', 'both'),
    ('Part 5 — every complex the metric averages', 'form'),
]
_code = [c for c in C if c["cell_type"] == "code"]
assert len(_code) == len(TITLES), f"{len(_code)} code cells, {len(TITLES)} titles"
for cell, (title, mode) in zip(_code, TITLES):
    cell["source"] = [f'#@title {title} ' + '{ display-mode: "%s" }\n' % mode] + cell["source"]
    cell["metadata"]["cellView"] = mode

for i, c in enumerate(C):
    c["id"] = f"cell{i:02d}"
nb = {"cells": C, "metadata": {
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "version": "3.12.0", "mimetype": "text/x-python",
                          "file_extension": ".py", "pygments_lexer": "ipython3",
                          "nbconvert_exporter": "python",
                          "codemirror_mode": {"name": "ipython", "version": 3}}},
      "nbformat": 4, "nbformat_minor": 5}
out = HERE / "demo.ipynb"
out.write_text(json.dumps(nb, indent=1, ensure_ascii=False) + "\n")
print(f"wrote {out}  ({out.stat().st_size/1024:.1f} KB, {len(C)} cells)")
