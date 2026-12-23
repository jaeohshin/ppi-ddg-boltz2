# The head's predictions

The 58.4M-parameter PreFold-dG head is not in this repository and will not be: it is the
other paper's model. But the claim this repository makes is a *difference* — the reader
against that head, on identical inputs and folds — and a difference whose second term is
a number in prose cannot be checked.

So the head's out-of-fold predictions are here instead, as the retraining runs wrote
them. Nine files: three splits, three seeds each, 5,731 variants per file.

```
head_rdenet_seed{42,1337,2024}.csv.gz
head_hom99_seed{42,1337,2024}.csv.gz
head_holdoutprot_seed{42,1337,2024}.csv.gz
```

Columns: `pdb`, `mut_id`, `fold`, `true_ddg`, `pred_ddg`. Predictions, not scores, so
`compare.py` computes the per-structure correlation, the difference and the paired
interval over complexes rather than quoting any of them.

## The aggregation, which the table did not state

The `head` column of the README's Results table is a **three-seed ensemble**: the seeds'
predictions are averaged, and that average is scored once. Scoring each seed and
averaging the three scores is a different, lower number:

| split | ensemble (the published figure) | mean of seed scores | per-seed |
|---|---|---|---|
| `rdenet` | **0.5893** | 0.5832 | 0.5850, 0.5869, 0.5776 |
| `hom99` | **0.5049** | 0.5030 | 0.5046, 0.5039, 0.5005 |
| `holdoutprot` | **0.5235** | 0.5156 | 0.5103, 0.5235, 0.5131 |

The published table reports the first and did not say so, which makes the difference
against the reader smaller than the other reading would give — by 0.006, 0.002 and 0.008
on the three splits. `compare.py` prints both so the choice is visible rather than
inherited.

## Where they came from

These are the retraining runs described in RESULTS.md §4.2, not the authors' own
checkpoints: the head was refitted from scratch under each split, three seeds each, on
the same pickles and the same folds the reader uses. That is what makes the comparison
one of models rather than one of training protocols.

Their provenance outside this repository is the private experiment tree, under
`results/direct_delta_ablation/subtract/` for `rdenet` and
`analysis/reproduction_gap/results/head_{hom99,holdoutprot}/subtract/` for the other two.
Only the five columns above were carried over; the runs also recorded the separate
mutant and wild-type predictions, the checkpoint tag and the pair index, none of which
the comparison needs.

## The second arm: the same head on our own features

`head_rdenet_tplfull_seed{42,1337,2024}.csv.gz` are the same head trained on
features we extracted ourselves, rather than on the authors' released pickles.
Everything else is held fixed -- the `rdenet` split, the `subtract` prediction
mode, `group_min_size` 10, the three seeds, and the 58,407,245-parameter
architecture. Only `train_data` differs.

The extraction is `scaled_v1_r10_tplfull`: recycling 10 with every wild-type
complex's deposited structure supplied as a template, the variant `reproduction/`
identifies as matched to the authors' settings. Provenance outside this
repository is `prefold-dg-mechanism/results/scaled_v1_r10_tplfull_ablation/subtract/`.

Two bookkeeping notes, because this arm is keyed differently at source:

* The local runs key rows by SKEMPI `Mutation(s)_PDB` in SKEMPI's own token
  order, where the authors' cohort uses `Mutation(s)_cleaned` sorted. The keys
  here were translated into the authors' convention when these files were
  written, using the position dictionary of `reproduction/build_join.py`
  (4,008 entries, 0 conflicts), so no SKEMPI file is needed to read them.
* Six keys took two local rows each -- SKEMPI duplicate affinity entries that
  the authors' cohort aggregates and the local run does not. Those 6 keys
  (12 rows per seed) are dropped, leaving 5,723 of 5,735.

`reproduction/head_arm.py` scores both arms on the 5,081 rows they share, over
the 107 complexes carrying at least ten variants:

| features the head was trained on | per-structure PCC | SRCC |
|---|---|---|
| the authors' released pickles | 0.5811 | 0.5452 |
| our matched extraction | 0.5252 | 0.4875 |

**ours - authors: -0.0558 [-0.0863, -0.0279]**, paired over complexes, 10,000
draws, seed 0; the interval excludes zero. Per seed the difference is -0.066,
-0.053 and -0.049.

What it is for: our features cost the authors' own architecture about as much as
they cost our ridge, which loses -0.0400 [-0.0768, -0.0058] on the 128-wide pair
block under the same split (`docs/LOCAL_FEATURES.md`). The loss is a property of
the features, not of the reader that eats them. The two figures are not a paired
comparison with one another -- that table joins 5,326 rows over 110 complexes,
these 5,081 over 107 -- so they are read as two measurements of one effect, not
as a difference.

This arm exists only for `rdenet`. `hom99` and `holdoutprot`, the two controlled
splits where the reader-head gap clears zero, have no local-feature head yet.

## Checking them

`SHA256SUMS` holds a digest of each **decompressed** file, and `compare.py` verifies the
ones it reads. To check by hand:

```bash
cd head_predictions
for f in *.csv.gz; do printf '%s  %s\n' "$(gzip -dc "$f" | sha256sum | cut -d' ' -f1)" "${f%.gz}"; done | diff - SHA256SUMS && echo OK
```

The scores in the table above are reproduced by `compare.py` from these files, so a
disagreement with it is a disagreement with something checkable.
