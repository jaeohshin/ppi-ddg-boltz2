# Building the demo notebook

A specification for whoever implements the demonstration notebook. It states what to
build, which files to read, the numbers the result must match, and the five places where
a reasonable implementation silently produces a wrong table.

Read `README.md` first for what the project claims. This document only covers the demo.


## What the demo is

A Jupyter notebook that shows **the per-split per-structure PCC table** for the full
295,040-dimension reader, next to the published head and the 128-dimension pair block.

The division of labour is fixed: **the server computes, the notebook displays.** The
notebook is a viewer. It must not fit the model, download the feature pickles, or require
a GPU.


## The notebook needs no computation at all

Every number in the table is already committed to this repository. The fits were run on a
server and their outputs are in Git. The notebook reads JSON and renders it.

| file | what it carries | size |
|---|---|---|
| `docs/comparison_rdenet.json` | reader PCC at all 13 penalties, head ensemble PCC, the difference and its 95% interval at each penalty | 3.6 KB |
| `docs/comparison_hom99.json` | the same, for `hom99` | 3.6 KB |
| `docs/comparison_holdoutprot.json` | the same, for `holdoutprot` | 3.6 KB |
| `pair_block_scores.json` | the 128-dimension pair block, 37 penalties, four splits | 23 KB |
| `head_predictions/*.csv.gz` | the head's per-variant out-of-fold predictions, 3 splits x 3 seeds | 1.2 MB |
| `head_predictions/SHA256SUMS` | digests of those nine files, decompressed | 825 B |

**1.3 MB in total.** A `git clone` of this repository is 2.0 MB and contains all of it.
Requirements: `numpy`, `pandas`, `matplotlib`, `jupyter`. Nothing else.

The 6.8 GB feature pickles are **not needed** and should not appear in the demo path.


## The table the notebook must produce

Per-structure Pearson correlation: a correlation within each complex, averaged over the
116 complexes that carry at least ten variants. 5,731 variants, three folds.

| split | reader | head | reader − head | 95% interval | pair block alone |
|---|---|---|---|---|---|
| `rdenet` | 0.6031 | 0.5893 | +0.0138 | [−0.0236, +0.0539] | 0.5890 |
| `hom99` | 0.5733 | 0.5049 | **+0.0684** | [+0.0295, +0.1088] | 0.5784 |
| `holdoutprot` | 0.5788 | 0.5235 | **+0.0553** | [+0.0212, +0.0877] | 0.5759 |

If your notebook prints different numbers, it is wrong. Check it against the pitfalls
below before changing anything else.

The `reader` column is 295,040 features; `pair block alone` is 128. That the two agree on
the homology-controlled splits while differing on `rdenet` is finding 3 of the README, so
keep the last column in the table rather than dropping it for width.


## Five pitfalls

These are the ways an implementation goes wrong while looking correct.

### 1. Do not take the best penalty on `rdenet`

Each `comparison_*.json` has a `best_reader` key. Using it for every split is the obvious
implementation and it is wrong for `rdenet`.

| split | `best_reader` | what the table uses |
|---|---|---|
| `rdenet` | alpha 1, PCC 0.6264, difference +0.0370 | **alpha 31.6, PCC 0.6031, difference +0.0138** |
| `hom99` | alpha 31.6, PCC 0.5733 | the same — `best_reader` is correct here |
| `holdoutprot` | alpha 10, PCC 0.5788 | the same — `best_reader` is correct here |

The README quotes `rdenet` conservatively, at alpha 31.6 (0.6031) rather than at
`best_reader` (0.6264): two runs of the same procedure on identical inputs returned the
two settings. Taking the maximum
would report the project's weakest claim as its strongest: on `rdenet` the interval spans
zero at **every one of the 13 penalties** (`n_penalties_with_interval_excluding_zero` is
`0` in that file). Read the value at alpha 31.6 out of `penalty_curve` for `rdenet`, and
use `best_reader` for the other two.

Safer still: read all three from `penalty_curve` at the penalty named in the table above,
so no split depends on an argmax.

### 2. The headline is the difference, not the score

A single reader score carries about ±0.02 of penalty-selection noise; the
reader-minus-head difference does not. The inner selection surface is flat near its top
(0.006 across a 300-fold range of alpha) while the outer consequence is ten times larger,
and three nominally identical runs chose three different penalties.

So the notebook must present `reader − head` with its interval as the result, and the
reader column as a supporting figure. Do not build the demo around a single number like
"our model scores 0.579". `prefold_probe/spec.py`, key `why_no_selection`, is the
authority on this.

Bolding only the two intervals that clear zero, as the table above does, is the honest
emphasis: `rdenet` is the leaked split and its difference is not significant.

### 3. The head column is a three-seed ensemble

`head_ensemble.per_structure_pcc` is the predictions of three seeds averaged, then scored
once. `head_seed_mean_pcc` is each seed scored and the scores averaged. They differ by
0.006, 0.002 and 0.008 on the three splits, and the published table reports the first.

Use `head_ensemble`. Print `head_per_seed_pcc` alongside it if there is room, because the
distinction is invisible in a single figure. `head_predictions/README.md` has the full
table.

This holds for the per-complex views in Part 5 as well, which is easy to get wrong: they
once read `head_holdoutprot_seed42` while Part 3 headlined the ensemble, and a reviewer
comparing the two would have found the same comparison reported two ways. On one seed the
reader wins 75 of 116 complexes with a median within-complex r of 0.644 against 0.551; on
the ensemble it is 72 of 116, 0.644 against 0.580, and 3SGB is 0.741 against 0.628 rather
than 0.653. Only the second set can be put beside the 0.5759 / 0.5235 of Part 3. The
notebook now builds `HEAD_ENS` once in Block 0 and every head comparison reads it.

### 4. Per-structure PCC does not exist on small subsets

The metric macro-averages over complexes with **at least ten variants** (`MIN_GROUP = 10`
in `prefold_probe/evaluate.py`), which is 116 of the 333 complexes. On any subset that
lacks them the number is not interpretable and must not be shown. If the notebook offers
a filter or a per-complex drill-down, report `pcc` / `srcc` / `mae` there instead, and
label it as a different metric.

### 5. The labels are not energies

`y` is `log10(Kd_mutant in nM) − log10(Kd_wild-type in nM)`. The upstream code never
converts, so every MAE and RMSE in this repository and in the paper is in label units.
**Multiply by 1.364 for kcal/mol.** Correlations are unaffected. If the notebook shows an
axis labelled ΔΔG, say which unit it is in.


## Optional: scatter plots

The table needs no computation. Scatter plots of predicted against measured do, for one
side only.

- **Head predictions are committed.** `head_predictions/*.csv.gz` carry `pdb`, `mut_id`,
  `fold`, `true_ddg`, `pred_ddg` per variant. Verify them against `SHA256SUMS` — the
  digests are of the **decompressed** files — and plot directly.
- **Reader predictions are not committed.** Neither `reproduce.py` nor `compare.py` saves
  per-variant out-of-fold predictions; both keep only the score curve.

To get them, write a short script that fits the reader exactly as `compare.py`'s
`fit_reader` does and dumps `oof_by_alpha[alpha]` with `pdbs` and `mut_ids` to CSV. Do not
modify `reproduce.py` or `compare.py`; their outputs are the record the committed numbers
descend from.

Cost on the server, measured (16 cores, 60 GB): **2 minutes 50 seconds and 26.0 GiB peak
resident** for one split, so about 9 minutes for three. It needs the feature pickles.

If scatter plots are not worth a 26 GiB dependency, plot the penalty curve instead. It is
already in `penalty_curve` for all 13 points, it shows the flat selection surface that
pitfall 2 is about, and it costs nothing.


## Reproducing the committed numbers, if asked

The demo does not need this, but the question will come.

```bash
pip install -e .
python reproduce.py --pickles <dir> --split holdoutprot --verify-digest
python compare.py   --pickles <dir> --split holdoutprot
```

The pickles are the PreFold-dG authors' release at
[zenodo.org/records/20236663](https://zenodo.org/records/20236663), 6.8 GB for the pair.
`docs/PROVENANCE.md` pins both by size and sha256; `reproduce.py` checks the sizes on
every run and the digests with `--verify-digest`.

The model is closed form — one eigendecomposition per fold, no seed, no epochs, no early
stopping — so a given input and penalty return the same answer every time. This was
confirmed on 2026-11-19: a fresh run of `reproduce.py --split holdoutprot` reproduced the
committed `docs/comparison_holdoutprot.json` curve to within 3e-12 at all 13 penalties,
and the 128-dimension path reproduced `pair_block_scores.json` to within 2.7e-13 at all 37.

That is the reason the notebook reads committed output instead of recomputing: rerunning
costs 9 minutes and 26 GiB and returns the same digits.

### Environment

The fits were run under Python 3.12 with `numpy` 2.2.4, `scipy` 1.13.1, `pandas` 2.2.3.
A system Python carrying `numpy` 1.21.5 fails: SciPy requires >= 1.22.4, and the import
raises before anything runs. Pin the versions in whatever environment the notebook ships
with.

`pair_block.npz`, the 128-dimension cache, **is** in the repository — 2.6 MB, and the
demo notebook refits the model from it live in Part 4. It was gitignored until the
licensing question below was settled. Regenerating it needs the pickles:
`python pair_block.py --pickles <dir>`.

### On redistributing it

The cache is derived from the PreFold-dG authors' Zenodo record 20236663, which states
no licence; their code is BSD-3-Clause-LG, which covers software and does not mention
data. Nothing in either source grants or refuses redistribution of a derived feature
file, so this was a judgement, not a reading: the file ships. If the authors ask for it
to come down, it comes down, and `docs/LOCAL_FEATURES.md` records what the alternative
would cost — our own Boltz extraction scores 0.03 to 0.04 lower on this block.

The same judgement was made, on the same grounds, for two of mmCSM-PPI's three release
files. `mmcsm-ppi/data/release/blindtest.csv` (40 KB) and `blindtest_zemu.csv` (11 KB) are
committed, because Part 1 of the notebook cannot build the head-to-head table in Colab
without them and the authors' site is not a dependency a reviewer should have to clear.
They are labels and published predictions, not a redistribution of the method.
`train_set` is not committed — nothing in the demo reads it — and `fetch_data.py` still
pulls all three for anyone reproducing from scratch.
