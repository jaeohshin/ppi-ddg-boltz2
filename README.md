# ppi-ddg-boltz2

A linear reader of frozen Boltz-2 representations for protein–protein ΔΔG, and a
re-examination of the split it is measured on.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jaeohshin/ppi-ddg-boltz2/blob/main/demo.ipynb)
[![review package](https://img.shields.io/badge/평가단용-review%2F-blue)](review/)

**The 58.4M-parameter head adds nothing over a closed-form ridge on the features it is
given, and the advantage it appeared to have was leakage in the split.**

Run [`demo.ipynb`](demo.ipynb) in Colab with nothing installed: it clones this repository,
recomputes every number below, and refits the model in front of you in a few seconds.

## What this found

Identical inputs, the same cohort and the same folds, with the head refitted from scratch
under each split it is scored on.

**1. A ridge matches the head, and beats it once homology is controlled.** Level on
`rdenet`, the split this field uses (+0.014 [−0.024, +0.054]); ahead by +0.068
[+0.029, +0.109] on `hom99` and +0.055 [+0.021, +0.088] on `holdoutprot`. It also equals
the head on the published HER2 external test, having never seen HER2 at any point, while
the published protocol chooses its stopping epoch on it.

**2. The head's advantage came from the split.** `rdenet` groups variants by PDB id, which
leaves near-identical complexes on both sides of a fold boundary. Control for that and
*both* models lose accuracy — the problem is the split, not one subset of the data — but
the head loses twice as much, −0.086 against the ridge's −0.053. The published numbers
reproduce, so the reported accuracy is real. What does not survive is the explanation for
it: the accuracy comes from the Boltz-2 representation, not from the head that reads it.

**3. Of 295,040 features, 128 carry the signal.** Removing the two 147,456-wide sequence
blocks costs 0.038 on the leaked split and nothing measurable on either controlled split.
They help only when a close relative of the test complex sits in training — retrieval of a
known answer, not a model of the interaction.

Head capacity from 0.1M to 58.4M parameters, a nonlinear head, ESM-2 as an extra block and
richer inputs from the saved Boltz traces were each measured against a paired interval, and
none of them helped: what limits accuracy here is the data and the representation, not the
size of the model. `RESULTS.md` §5 lists every alternative with its interval.

None of this is a flaw in one paper — the PreFold-dG authors were careful by the standards
of this literature. A survey of the literature turned up no paper on this task that reports
a linear or otherwise trivial baseline as a control. `RESULTS.md` §7.

## Results

Per-structure Pearson correlation: a correlation inside each complex, averaged over the
116 complexes carrying at least ten variants. Intervals are paired bootstraps over
complexes.

| split | external leakage | reader | head | reader − head | **pair block alone** |
|---|---|---|---|---|---|
| `rdenet` (what the field uses, grouped by PDB id) | 56% | 0.603 – 0.626 | 0.589 | +0.014 [−0.024, +0.054] | 0.589 |
| `hom99` (ours, 99% chain identity, 127 groups) | not measured | 0.573 | 0.505 | **+0.068 [+0.029, +0.109]** | **0.578** |
| `holdoutprot` (SKEMPI curators' own groups, 159 groups) | 0%† | 0.579 | 0.524 | **+0.055 [+0.021, +0.088]** | **0.576** |
| `ppiformer` (the folds released with PPIformer — same `Hold_out_proteins` feature, four folds) | 0% | — | — | — | 0.573 |

Every row recomputes from this repository and the released pickles —
`python compare.py --pickles <dir> --split holdoutprot` — which also reports the difference
at every penalty in the grid. Reports land in `docs/comparison_*.json`, and `docs/DEMO.md`
sets the recomputed values beside this table. The `head` column is the three-seed ensemble
of the stored predictions, which runs 0.002 to 0.008 above the mean of the three seeds'
own scores; both are printed.

**Why `rdenet` is not enough.** At 99% chain identity the cohort's 50 antibody–antigen PDB
ids collapse to 22 independent clusters, one of them fourteen hen-lysozyme complexes: the
same antibody sits on both sides of the split while the model is being fitted. The two
controlled splits were built on unrelated principles — ours by clustering chain sequences,
the other from the SKEMPI curators' own `Hold_out_proteins` column — and agree on the gap
to within 0.013, with `holdoutprot` the *looser* grouping of the two, so the gap is not an
artefact of over-strict grouping.

The leakage percentages are not ours: they are the iDist measurements of Bushuiev et al.,
arXiv:2404.10457 — an alignment-free approximation of iAlign over interface structures. The
56% is their figure for the PDB-code split `rdenet` follows. † The 0% is their figure for
the **released PPIformer folds**; `holdoutprot` is not that fold assignment (the two agree
on 59% of rows) but groups by the same `Hold_out_proteins` feature, so it inherits the
property by construction rather than by measurement.

The `rdenet` reader entry is a range because two runs of the same procedure on the same
inputs selected different penalties. A single reader score carries about ±0.02 of
penalty-selection noise; the reader-minus-head difference does not. `docs/SELECTION.md`.

The published numbers were reproduced from the released pickles before anything was
compared to them — SKEMPI per-structure PCC 0.622 against 0.611 as printed, HER2 external
test 0.546 [0.483, 0.606] against 0.524. The published values lie inside our intervals, so
this is a match, not a win. `RESULTS.md` §2 and §3.3.

## A second baseline: `mmcsm-ppi/`

`mmcsm-ppi/` scores any predictor against mmCSM-PPI (Rodrigues, Pires & Ascher, *NAR*
2021) using the predictions shipped inside the authors' own released files, so nothing has
to be reimplemented. On its 595-mutation blind set the ridge scores Pearson 0.865 against
0.702 on the 586 rows both models cover, a paired difference of +0.163 [+0.062, +0.351]
over 66 complexes. That split is lenient — 516 of the 586 scorable rows sit on complexes
the training release contains — so the margin is measured largely on proteins both
methods have seen. `docs/FAMILY_SPLIT.md` refits it with whole families held out, and
`mmcsm-ppi/README.md` documents the harness. The two halves of this repository share no
code and no cohort.

## The model

Three blocks arrive glued together: `wsi` and `ws` at 147,456 numbers each, and `wz` at
128. Fit one ridge penalty to that concatenation and the two large matrices decide the
solution, burying `wz` — which is where most of the signal is. That costs about 0.09. The
fix is to standardise each block on the training rows, form its Gram matrix, divide by the
block's width, and sum.

```python
K = np.zeros((n, n))
for X in (wsi, ws, wz):                 # mutant minus wild type, per block
    z = (X - X[train].mean(0)) / X[train].std(0)
    K += (z @ z.T) / X.shape[1]         # <- the whole trick

w, V = np.linalg.eigh(K[train][:, train])
pred = K[test][:, train] @ (V @ ((V.T @ (y[train] - y[train].mean())) / (w + alpha))) + y[train].mean()
```

That is the entire model: one eigendecomposition serves the whole penalty grid. No seed,
no epochs, no early stopping — the same input and penalty give the same answer every time.
`RESULTS.md` §3.2 has the block-penalty experiment, including a reading of it that was
withdrawn.

## Install and run

```bash
pip install -e .                      # NumPy, SciPy, pandas, scikit-learn, joblib. No GPU.

python reproduce.py --pickles <dir with skempi_{mut,wt}.pkl> --split rdenet
python compare.py   --pickles <dir> --split holdoutprot   # reader vs head, with the gap
python -m prefold_probe.spec          # what the model is, and the experiment behind each choice
```

About 25 GB of RAM: the two 147,456-wide blocks are 6.8 GB in float32 for the full cohort,
and the kernel is formed in float64 because a float32 accumulation moves the third decimal.

This repository ships code and split files, not data. The feature pickles are the
PreFold-dG authors' release, hosted at
[zenodo.org/records/20236663](https://zenodo.org/records/20236663) (6.4 GB for the mutant
file); pass the directory holding them to `reproduce.py`.

## What the reader is given

| | |
|---|---|
| Required | `skempi_mut.pkl` and `skempi_wt.pkl` as released by the PreFold-dG authors, and a `PDB,fold` split file, both pickles pinned by size and sha256 in `docs/PROVENANCE.md` |
| Used | the mutant-minus-wild-type difference of `wsi`, `ws` and `wz` |
| Never used | a sequence model, an inverse-folding model, any structure beyond what Boltz-2 already pooled, HER2 at any point during fitting |

The label is `log10(Kd_mutant in nM) − log10(Kd_wild-type in nM)`, not kcal/mol — the
upstream code never converts, so published MAE and RMSE are in label units; multiply by
1.364 for energies. This repository also reproduces the published loader's pairing exactly,
including its one known defect: it pairs a mutant with the first wild-type record sharing
its four-letter PDB id, so 35 variants in 2C5D, 3SE3 and 3SE4 carry the wrong wild type.
Keeping it is deliberate — fixing it would make these numbers incomparable with the
published ones.

## How to read the numbers here

Rules this project arrived at the hard way; every point estimate believed without them was
later overturned.

- Per-structure PCC is interpretable only on the full cohort, where 116 complexes carry ten
  or more variants. Subset ablations report pcc / srcc / mae instead.
- Every difference comes with a paired bootstrap **over complexes**. Resampling variants
  holds the complex set fixed and understates the spread.
- A score on `rdenet` includes 56% leakage. Generalisation claims belong to `hom99` or
  `holdoutprot`.
- A single reader score carries ±0.02 of penalty-selection noise. Quote the reader-minus-head
  difference instead of a score on its own.

## Where everything else is

This README is an overview. It is not the primary record of anything above.

| | |
|---|---|
| [review/](review/) | the review package, in Korean: run it in Colab with nothing installed, what each file is, and where to push back |
| `RESULTS.md` | the full record: every experiment in the order it was run, with the measurement that settled it, and a section for the ones withdrawn |
| `docs/` | the splits and their leakage, inside the 128-wide pair block, how the penalty is chosen, provenance with hashes, the published figures quoted beside ours, and a walkthrough of the demo |
| `data/split/` | `hom99.csv` (127 groups by 99%-identity chain clusters) and `holdoutprot.csv` (159 groups from SKEMPI 2.0), beside the published `rdenet.csv` and `ppiformer.csv` — the part of this repository most likely to be useful elsewhere |
| `prefold_probe/` | the reader itself, about a hundred lines: `reader.py` the block-penalised kernel ridge, `features.py` the three difference blocks, `cohort.py` the published pairing with its defect, `evaluate.py` per-structure PCC and the paired bootstrap |
| [head_predictions/](head_predictions/README.md) | the head's out-of-fold predictions, three splits × three seeds, so the column it is compared against is checkable |
| `reproduction/` | refitting on our own Boltz-2 inference instead of the authors' pickles |
| `figures/` | the blind set drawn as measured against predicted, and barnase–barstar rendered with PyMOL |
| `VERIFICATION.md` | what is checked before a number here is believed |

The import path is `prefold_probe`, from the repository's earlier name.

## Citation

The method and the data this builds on:

- Park et al. PreFold-dG. *Bioinformatics* 42(Supplement_2), btag489 (2026).
- Jankauskaitė et al. SKEMPI 2.0. *Bioinformatics* 35, 462–469 (2019).
- Passaro et al. Boltz-2. (2025).
