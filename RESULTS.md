# Results

The record behind every number in the README. Source experiments are in the working
repository `jaeohshin/prefold-dg-mechanism`, whose ledger (`docs/EXPERIMENTS.md`) carries
the commit, inputs, command, job id and artifact path for each; the date in parentheses
is the ledger entry.

Metric throughout: **per-structure PCC**, a Pearson correlation inside each complex
averaged over the complexes with at least ten variants (116 of 334 on the full cohort).
Labels are differences of log10(Kd in nM), not kcal/mol — multiply by 1.364. Intervals
are paired bootstraps over complexes.

---

## 1. How the question changed

The project asked three questions in sequence; each answer produced the next question.

| stage | period | question | outcome |
|---|---|---|---|
| 1 | 2026-09-02 – 09-08 | at which Boltz-2 layer and recycle does ΔΔG information appear? | on a 100-pair pilot, mutation-centred representations did not beat the mean baseline: MAE 1.508 against 1.500 kcal/mol, −0.008 [−0.114, +0.095]. Extended to the full 5,735-variant cohort |
| 2 | 09-12 – 10-07 | why do our own extracted features train 0.12 worse than the authors' released ones? | the wild-type template. Confirmed by the corresponding author |
| 2b | 09-20 – 10-06 | does changing the head, or combining with Pythia-PPI, help? | every route's interval covers zero |
| 3 | 10-07 – 10-08 | what is the head reading out of its input? | a linear reader matches it, and beats it once homology is controlled |

## 2. The reproduction gap, and what closed it

Running the published `main.py` on the authors' released pickles gives per-structure PCC
0.590 against the 0.611 in print. Running it on features extracted by this project's own
Boltz-2 pipeline gave 0.492. That 0.12 was traced over three weeks:

| date | test | result | reading |
|---|---|---|---|
| 09-13 | recycle 3, own trace | 0.492 against the authors' 0.590 | recycle count suspected |
| 09-14 | re-extract at recycle 10 | 0.468, worse | recycle count is not the cause |
| 09-17 | decompose the gap from existing artifacts | 131 of 328 wild-type complexes pool over the wrong interface; ipTM correlation with the authors only 0.485 | structure quality |
| 09-18 | freeze the authors' head, replace the features of the 12 worst complexes | 0.159 → 0.451 (authors 0.540) | 77% of the gap recovered; full re-extraction submitted |
| 09-19 | full template re-extraction, recycle 10 | mutant-minus-wild-type cosine on `wz` 0.577 → 0.953; ipTM 0.911 against the authors' 0.914; training 0.5289 ± 0.009 | half the gap closed |
| 10-06 | labels | wild type identical 5,471/5,471, mutant 99.3% | labels are not the cause |
| 10-07 | re-run our own pipeline against itself | self-reproduction cosine 1.00000 | no global setting remains; the residual is per-variant |
| 10-07 (f) | **the corresponding author replied** | both mutant and wild type were folded with the wild-type PDB as a template; checkpoint SHA-1 matches; MSA greedy pairing; sequence mismatches fixed by alignment | **closed** |

The authors' Boltz runs saw the deposited structure and ours did not. With templates, our
`wz` mutation response agrees with theirs at cosine 0.95 — better than two of our own
template-free runs agree with each other (0.92).

One difference remains untested: the authors corrected RCSB/SKEMPI sequence mismatches by
alignment and we did not.

## 3. The head reads something linear

### 3.1 Which blocks carry the signal

Branch ablation on a frozen head, replacing one branch by its mean (09-20):

| branch removed | cost |
|---|---|
| `wz` (128 numbers) | −0.082 / −0.087 |
| `ws` (147,456) | −0.046 |
| `wsi` (147,456) | −0.025 |

58.3M of the head's 58.4M parameters sit in the two flattening layers that read `wsi` and
`ws`. The 128 numbers of `wz` carry most of the signal.

### 3.1b Which block generalises (11-15)

Section 3.1's branch ablation removed one branch from a frozen head. This refits the
reader from scratch on block subsets, so each arm gets its own penalty curve rather than
being judged with the full model's. Per fold the three per-block Grams are computed once
and every arm is a subset sum, so the five arms cost one pass over the features
(`block_ablation.py`; `pair_block.py` extends the penalty grid for the 128-wide arm,
whose optimum sat above the shared grid's ceiling).

Best per-structure PCC on each arm's own curve:

| arm | width | `rdenet` | `hom99` | `holdoutprot` | `ppiformer` |
|---|---|---|---|---|---|
| `all` | 295,040 | 0.6264 | 0.5733 | 0.5788 | — |
| **`wz`** | **128** | 0.5890 | **0.5784** | 0.5759 | 0.5731 |
| `seq` (`wsi`+`ws`) | 294,912 | 0.5604 | 0.4519 | 0.4915 | — |
| `ws` | 147,456 | 0.5583 | 0.4496 | 0.4882 | — |
| `wsi` | 147,456 | 0.3261 | 0.2993 | 0.3059 | — |

Paired over complexes, 10,000 draws, `wz` against `all` on identical rows and folds:

| split | external leakage | `wz` − `all` | 95% CI |
|---|---|---|---|
| `rdenet` | 56% | **−0.0383** | [−0.0725, −0.0036] |
| `hom99` | not measured | +0.0051 | [−0.0111, +0.0228] |
| `holdoutprot` | 0% | −0.0040 | [−0.0405, +0.0369] |

**Removing the 294,912 sequence dimensions costs a significant 0.038 on the leaked split
and nothing distinguishable from zero on either controlled one.** That is the signature of
retrieval rather than of representation: those dimensions help when a near neighbour of the
test complex is present in training, and not otherwise. It also accounts for most of the `rdenet`-to-`hom99` drop —
0.038 of the reader's 0.053.

Two further readings:

- **`wsi` is nearly inert.** Alone it reaches 0.30–0.33 against `ws`'s 0.45–0.56 at
  identical width, and `seq` (0.4519 on `hom99`) is within 0.002 of `ws` alone (0.4496):
  adding 147,456 numbers to `ws` changes nothing. Section 3.1's frozen-head ablation
  agreed in rank (`wz` −0.085, `ws` −0.046, `wsi` −0.025) but could not show that the
  third block is dispensable, because it never refitted without it.
- **The 128-wide arm wants a much heavier ridge**: optimal alpha 56 on `rdenet`, 100 on
  `hom99` and `ppiformer`, 562 on `holdoutprot`, against 1–31.6 for the full reader. The
  original 13-point grid stopped at 1,000 with the `holdoutprot` curve still rising, which
  is why `pair_block.py` sweeps to 10^7 and asserts the argmax is interior.

So the model to report for any claim about a new complex or a new family is a ridge on 128
frozen pair-block numbers. The same conclusion was reached independently on the mmCSM-PPI
cohort under leave-one-family-out (`docs/FAMILY_SPLIT.md`), where dropping the sequence
blocks cost 0.0011 Pearson.

### 3.2 The block penalty

Reading the three blocks under one shared ridge penalty scores about 0.53; the two large
matrices dominate the small one. Giving each block its own penalty — dividing each block's
Gram by its width — gives 0.59 to 0.62 (10-07 b, c).

| comparison | reader | head | difference |
|---|---|---|---|
| our template features, `rdenet` | 0.589 | 0.521 | +0.069 [+0.039, +0.099] |
| authors' features, `rdenet` | 0.607 | 0.580 | +0.027 [−0.009, +0.059] |
| full cohort, 5,735 | | | +0.051 [+0.023, +0.078] |
| Stage A split, variants shared with Pythia-PPI | 0.553 | 0.513 (Pythia 0.441) | +0.040 [+0.010, +0.072] |

A fair summary of these is **+0.04 to +0.05**. Six checks passed, including an independent
primal solver reproducing the kernel path to within 0.001, selection by the head's own
criterion (inner MAE) rather than the reported metric, and the full cohort with the
published loader's pairing. The reader is never below the head under any condition tested.

Reading the authors' features and ours with the same reader differs by −0.017 [−0.045,
+0.010] — indistinguishable. **The residual gap was the head, not the features.**

The GPU head-tuning grid was deliberately not run: no finite grid can establish that no
training procedure reaches the reader.

An earlier explanation of the block penalty — that it protects weak blocks from strong
ones — was **withdrawn** (10-08 b). A control adding a deliberately weak block showed the
0.049 is the cost of the single shared penalty itself.

### 3.3 Clean-room reproduction and the external test

From the released pickles alone (10-07 d, e):

| | here | printed |
|---|---|---|
| SKEMPI per-structure PCC | 0.622 | 0.611 |
| SKEMPI per-structure SRCC | 0.597 | 0.573 |
| SKEMPI overall PCC | 0.744 | 0.750 |
| SKEMPI AUROC | 0.798 | 0.790 |
| HER2, 419 variants, PCC | 0.546 [0.483, 0.606] | 0.524 |
| HER2, SRCC | 0.542 | 0.529 |

The printed column, its table numbers and the protocol behind it are recorded verbatim in
[`docs/PUBLISHED_FIGURES.md`](docs/PUBLISHED_FIGURES.md), together with the figures of the
other published method we quote beside ours.

Higher on all five HER2 folds, but the published value is inside the interval: a match,
not a win. Two asymmetries favour the reader and should be stated — it never sees HER2,
while the published protocol selects a stopping epoch on it.

### 3.3a What the HER2 label actually is (12-22)

Asked whether every number here comes from SKEMPI, and the answer traced back through the
upstream code. It does not: the HER2 row above is the one external dataset. What that row
measures was not obvious, and is recorded here because the pickle stores an absolute
affinity while the task is a difference.

**Provenance.** The labels are `data/HER2_binders.csv` in the PreFold-dG tree, which is
GearBind's file — public at
[`DeepGraphLearning/GearBind`](https://github.com/DeepGraphLearning/GearBind/blob/main/data/HER2_binders.csv)
under Apache-2.0, 40,327 bytes, 419 rows. The copy here is byte-identical except for one
line: a wild-type row `1.94,,0,0.0,1n8z.pdb,HL,A` inserted as line 2, giving 420. The 419
is therefore GearBind's set exactly. Every row is `1n8z` — trastuzumab Fab (chains H, L)
against HER2 (chain A) — with 1 to 13 substitutions in HCDR3, positions H105-H117, and
KD from 0.56 to 2,523.90 nM. The Boltz features are `processed_data/her2.pkl`
(465,350,272 bytes) from the same Zenodo record as the SKEMPI pickles.

**The label is a ΔΔG, in SKEMPI's own unit.** Three steps, none of them local to
this repository:

| step | file | what it does |
|---|---|---|
| store | `process_data.ipynb` | `labels = log10(1e9 * KD[nM])` — absolute, and the same form as SKEMPI's `log10(1e9 * Affinity_mut_normalized)` / `Affinity_wt_parsed` |
| pair | `src/dataset.py`, `load_dataset('her2')` | row 0, the added wild type, is held out as WT; rows 1-419 are the mutants, each paired to it |
| subtract | `main.py`, train and eval alike | `ddg_y = mut_y - wt_y` |

So the target is `log10(1e9*KD_mut) - log10(1e9*KD_wt) = log10(KD_mut / KD_wt)`: the 1e9
cancels and what is left is the SKEMPI label to the letter. Multiply by 1.364 for
kcal/mol. **The HER2 row of 3.3 is therefore a ΔΔG result, not the absolute-ΔG
task of §3.4**, and the wild-type row GearBind does not ship is load-bearing rather than
decorative.

**One inherited inconsistency, measured and harmless.** GearBind's own `ddG` column is
`0.5925 * ln(KD / 1.90)` — residual at most 3.5e-4 over all 419 rows, so their reference
wild type is 1.90 nM, against the 1.94 nM of the row PreFold-dG added. That is a constant
0.0123 kcal/mol on every row: Pearson and Spearman are unchanged, and no HER2 RMSE or MAE
is quoted anywhere here. Incidentally `0.5925 * ln(10) = 1.3643`, so GearBind and SKEMPI
carry the same RT behind the 1.364 factor.

**What was verified, and what was not.** The chain above is PreFold-dG's code, read
directly. The run that produced 0.546 is *not* in this repository — nothing here loads
`her2.pkl` or `HER2_binders.csv` — so the exact script was not re-read. It cannot differ
on this point, though: `her2.pkl` carries no label but the absolute log10 Kd, and the only
wild type available is that first row, so any fit from the pickles alone forms the same
difference.

### 3.3b Pooled correlation, measured because a table asked for it (12-22)

Everything above macro-averages inside complexes. The published rows we are set beside
also print a correlation pooled over all test mutations, and a comparison table that
leaves our cell empty reads as though the figure were missing rather than unmeasured.
So it was measured, on `rdenet`, from the same out-of-fold fit (`overall_pcc.py`,
`overall_pcc_rdenet.json`):

| | per-structure | pooled over all 5,731 |
|---|---|---|
| alpha 31.6, the penalty this repository quotes | 0.6031 | **0.7076** |
| alpha 1, the grid argmax | 0.6264 | **0.7455** |
| PreFold-dG, printed | 0.6109 | 0.7500 |
| PreFold-dG, clean-room here (§3.3) | 0.622 | 0.744 |

The run reproduces all thirteen recorded per-structure values on the curve to four
decimals, so the pooled column comes from the same fit as the headline.

Two things follow. The pooled figure is the higher of the two everywhere on the grid,
by about 0.12 at the argmax: pooling mixes the spread between complexes into the
correlation, which is why the macro-average is the headline here and in the papers
(PreFold-dG: *"macro-average per-structure PCC and SRCC ... consistently to prior
studies"*). And on both metrics this model and PreFold-dG's are not distinguishable on
this split; the margin this project has over a published tool is on the mmCSM-PPI blind
set, not here.

Not a confidence interval: the two rows are two penalties on one grid, a sensitivity
band. The grid argmax is not quoted as the result for `rdenet` — see
[`docs/DEMO.md`](docs/DEMO.md) on why alpha 31.6 is the conservative quote.

### 3.4 The absolute ΔG task comes free

The paper's Table 4 task — predict mutant and wild-type ΔG separately and subtract — is
also linear (10-08 a): overall PCC 0.723 / SRCC 0.725 against the paper's 0.711 / 0.712.
RMSE is worse (2.26 against 1.72 kcal/mol; a ranking penalty compresses between-complex
scale). The decomposition costs −0.001, because for a linear reader
`w·x_mut − w·x_wt = w·(x_mut − x_wt)` — no shared neural module is needed to do it.

## 4. Homology

### 4.1 The antibody subset, and why the split had to change

Antibody–antigen variants (933, 50 PDB ids, 25 scored) score 0.47–0.48 against 0.64–0.66
for the rest, a difference of +0.17 to +0.18 [+0.04, +0.31] (10-08 d). Not a composition
artefact: within-complex ΔΔG spread 0.476 against 0.488, 27 variants per complex against
24. This is substantially the same data as Hummer et al.'s `Experimental_ddG_608`.

Computing chain identity between those complexes from the Boltz input sequences (10-08 e):
at 99% identity the **50 PDB ids collapse to 22 clusters** and the 25 scored ones to 13,
with a single cluster of 14 complexes. A split by PDB id puts the same antibody on both
sides.

Re-measured from an independent starting point on 2026-12-22 -- the AB/AG rows of
`skempi_v2.csv` rather than the Boltz inputs, and RCSB's deposited FASTA for the 23
entries absent from the local set -- the same aligner returns the same 50 entries, the
same 22 clusters and the same cluster of 14. One wording correction to the figure as it
has been quoted: **13** of those 14 have hen egg-white lysozyme as the antigen. The
fourteenth, 1DVF, is an anti-idiotypic antibody with no lysozyme in it at all; it joins
the cluster because it shares the D1.3 antibody chains with 1VFB. The cluster is held
together by a shared antibody as much as by a shared antigen, which is the point the
number was making.

### 4.2 Refitting under control

611 distinct wild-type chain sequences over the 333 cohort PDB ids were clustered by
single linkage; two PDB ids are linked when they share a chain cluster (10-08 f, g, h).

| split | reader | head | reader − head |
|---|---|---|---|
| `rdenet` (PDB id) | 0.603 / 0.626 | 0.589 | +0.014 [−0.024, +0.054] |
| `hom99` (127 groups) | 0.573 | 0.505 | +0.068 [+0.029, +0.109] |
| `holdoutprot` (159 groups) | 0.579 | 0.524 | +0.055 [+0.021, +0.088] |

The reader falls −0.053 [−0.086, −0.021] from `rdenet` to `hom99`; the head falls −0.086,
and −0.162 on the antibody subset. **Both fall**, so the leakage is about split
strictness in general rather than antibodies specifically — and part of the headline 0.62
is homology recall. But the head falls twice as far.

Note against a "more room to fall" account: the reader starts higher (0.626 against 0.589)
*and* falls less.

The two `rdenet` reader values are the open penalty-selection problem of §7.1 in the
headline table. Both come from `docs/comparison_rdenet.json`: the penalty curve gives
0.6264 at alpha 1 and 0.6031 at alpha 31.6, and two runs of the same selection procedure
on identical inputs returned the two settings. The quoted difference, +0.0138 against the
head's 0.5893, is the conservative end (alpha 31.6). An earlier pair of runs gave 0.6040
(`table2_comparison.py`) and 0.6216 (the report run) with a difference of +0.0147
(2026-10-08 d); those scripts live in the working repository and their numbers are not
reproducible from here, so the committed curve is what this table quotes. The `hom99` and
`holdoutprot` rows carry no such ambiguity — there the difference is the subtraction of
the two columns. This is the clearest reason the project settled on quoting the gap
rather than a reader score.

`holdoutprot` is the SKEMPI curators' own grouping, and is the feature PPIformer built its
SKEMPI folds on — which is why Bushuiev et al.'s 0% leakage, measured on those released
folds rather than on ours, carries over to it by construction. It is also the looser of the two controlled
splits (159 groups against 127), so the gap is not an artefact of over-strict grouping.
Two splits built on unrelated principles agree to within 0.013.

## 5. What did not work

| approach | outcome | date |
|---|---|---|
| mutation-centred representations, 100-pair pilot | MAE −0.008 [−0.114, +0.095] against a mean baseline | 09-08 |
| other Pairformer layers and recycles (88 snapshots) | flat after recycle 3–4; best +0.005 [−0.019, +0.031] | 09-20 |
| site-local features | pcc/MAE signal present, per-structure interval covers zero | 09-20 |
| an MLP on the same input | −0.002 [−0.021, +0.017] on the full data | 09-21 |
| distillation from teacher soft labels | +0.011 [+0.004, +0.018]; a regularisation effect | 09-20 |
| combining with Pythia-PPI | residual correlation 0.765; a per-variant gate is not learnable (0.47 against a 0.50 base rate) | 09-30, 10-06 |
| richer inputs from the saved traces | ≤ +0.01 over a reader that reads all three tensors | 10-07 a |
| ESM-2 650M as an extra block | 0.596 against 0.615; not significant | 10-07 i |
| Pythia-PPI predictions as a block | 0.587 against 0.593; averaging outputs 0.591 | 10-08 b |
| head capacity, 0.1M to 58.4M | all below the reader; the converse is not provable on a finite grid | 10-07 c |

Half the training complexes to all of them is worth +0.029 [+0.013, +0.047] to the reader
and +0.040 [+0.021, +0.058] to an MLP (09-21), so coverage contributes — but it is not the
only bottleneck, and Hummer et al. put the requirement for a test Pearson above 0.85 at
≥90,000 measured values against SKEMPI's 5,731.

## 6. Withdrawn and corrected

Kept because the corrections are part of the record.

| original claim | correction |
|---|---|
| templates do not improve training (09-15) | per-structure PCC on 600 variants averages six complexes — not measurable (09-16). On the full cohort, +0.06 (09-19) |
| the authors' Boltz settings are unpublished (09-16) | they are in Supplementary Table S2 (10-06) — though those settings alone do not reproduce the features |
| a "sample-size effect" explains the gap (09-15) | a metric artefact; withdrawn (09-16) |
| the pooled input is the limit, not the head (09-20) | half right. Head capacity is not the answer, but the cause was wrong: a single-penalty ridge was hiding the head's loss (10-07) |
| block penalties protect weak blocks from strong ones (10-07 i) | it is the cost of the single penalty itself; withdrawn (10-08 b) |
| reader and head are "comparable" (10-07) | only on `rdenet`; under homology control the reader leads significantly (10-08 g, h) |

## 7. Open

1. **Penalty selection.** Three nominally identical runs chose three different penalty
   sets, landing between 0.604 and 0.622. The inner surface is flat (0.006 across a
   300-fold range) while the outer consequence is 0.064, and nested CV's smaller inner
   folds bias toward over-regularisation. float32 and float64 behave identically. The
   conclusion is unaffected — the gap is positive from alpha 1 to 1000 — but a single
   reader score must not be quoted.
2. The paper's RMSE and MAE are higher than a retrained head's, and the retrained head
   scores 0.028 below the printed PCC. Unexplained.
3. Whether antibody–antigen is intrinsically harder or only more homologous. Under control
   both subsets fall, so this is unsettled. Testable cheaply: correlate per-structure
   performance against MSA depth and Boltz-2 confidence, on the hypothesis that somatically
   hypermutated CDRs carry little evolutionary covariation.
4. The effect of the sequence-mismatch alignment correction the authors applied.
5. Output form. A Letter addressed to one paper is neither planned nor excluded; the
   argument against has strengthened, since the authors were careful by the standards of
   this literature — they excluded nine HER2-homologous entries by Smith-Waterman before
   their external test, which others using the same test set do not — while a survey found
   that **no paper in this literature reports a linear or trivial baseline as a control**.
   That makes the finding a property of the field rather than of one paper.
