# Does the 128-wide block survive replacing the feature producer?

`reproduction/` swapped the whole feature producer for a local Boltz-2 extraction and
refitted the **295,040-feature reader** on the mmCSM-PPI blind arm: 0.8751 against the
authors' 0.8723, a difference of +0.003 [-0.032, +0.022]. That test is what licenses the
claim that the published result does not rest on files produced elsewhere.

This is the same question asked of the **128-wide pair block**, on the SKEMPI splits,
which had not been measured. The answer is different, and the difference is the point.

## Design

The local extraction is `scaled_v1_r10_tplfull` -- recycling 10 with every wild-type
complex's deposited structure as a template, the variant `reproduction/` identifies as
matched to the authors' settings. The other local variant, `scaled_v1_recycle3`, is a
wrong-variant run and is not used here.

The join covers **5,326 of the 5,817 cohort rows** (403 mutant records unmapped, 88 with
no `wt_id` in the prepared cohort; no wild-type structure was missing). **Both arms are
scored on exactly those rows**, so a row-set difference cannot enter the comparison. Same
splits, same 37-point penalty grid, same selection rule as `pair_block.py`.

Dropping 8% of the cohort is itself almost free, which is what makes the rest readable:

| split | authors' features, all 5,731 | authors' features, these 5,326 |
|---|---|---|
| `rdenet` | 0.5890 | 0.5900 |
| `hom99` | 0.5784 | 0.5783 |
| `holdoutprot` | 0.5759 | 0.5748 |

## Result: the local features are measurably worse here

Per-structure PCC, 110 complexes, paired bootstrap over complexes.

| split | authors' | local | local − authors | |
|---|---|---|---|---|
| `rdenet` | 0.5900 | 0.5500 | **−0.0400** [−0.0768, −0.0058] | clears zero |
| `hom99` | 0.5783 | 0.5508 | −0.0275 [−0.0679, +0.0125] | spans zero |
| `holdoutprot` | 0.5748 | 0.5345 | **−0.0403** [−0.0811, −0.0000] | clears zero, barely |

So on this block the two producers are **not** interchangeable, where on the full reader
they were. `reproduction/` predicted exactly this and said why: `wz` carries a residual
that is 4.8% of the vector norm, so subtraction amplifies any disagreement 7.2x -- more
than in either sequence block. The full reader can lean on the 294,912 sequence
dimensions when `wz` is noisy. The pair block has nothing else to lean on.

## But the loss is concentrated, not general

The mean is not the typical complex. On `holdoutprot`:

| | |
|---|---|
| complexes where local is worse | 58 of 110 |
| complexes where local is better | 52 of 110 |
| **median** change in within-complex r | **−0.0055** |
| mean change | −0.0403 |
| complexes losing more than 0.15 | 19 |
| mean change after dropping the five worst | −0.0104 |

Half the complexes are unaffected or better. A handful collapse outright: `3SE4` goes
from +0.987 to −0.051.

Grading by how far the local `wz` difference agrees with the authors', per complex:

| median difference-vector cosine | complexes | mean change in r |
|---|---|---|
| **above 0.9** | 65 | **+0.007** |
| below 0.5 | 22 | **−0.171** |

**Where the features agree, the model is equally good.** The entire deficit lives in
complexes whose local extraction produced a different difference vector. Over the whole
cohort that cosine is median 0.952 but mean 0.739, with a 10th percentile of 0.091 -- a
long bad tail under a healthy middle.

Cosine does not explain all of it. `1JRH` (cosine 0.915) and `3SE3` (0.982) each lost
0.495, so a complex can agree on the median row and still have a few rows wrong enough to
break the ranking inside it. The rank correlation between per-complex cosine and change
in r is 0.346.

## What this does and does not license

It does **not** show that locally produced features cannot drive this model. It shows that
*this* extraction has a defect confined to roughly a fifth of the complexes, and that the
other four fifths cost nothing. That is a pipeline bug to find, not a limit of the
approach -- and the per-complex table in `local_features_pair_block.json` names the
complexes to start with.

It does mean the local cache is **not a drop-in substitute** for the authors' in anything
that quotes these numbers. `pair_block_local.npz` is not the same model as
`pair_block.npz`; it scores 0.03 to 0.04 lower and must be reported as its own arm.

## Why this was run at all

Redistributing the authors' `pair_block.npz` is not clearly licensed: the PreFold-dG code
is BSD-3-Clause-LG, which covers software, while the Zenodo record the features come from
(20236663) states no licence at all. A cache built from our own inference would carry no
such question, and shipping it would have settled the matter on the evidence rather than
on a judgement.

It cannot, because it is not the same model: 0.03 to 0.04 lower, two of three intervals
clear of zero. So the authors' cache is what the notebook fits, as a judgement call
recorded in `docs/DEMO.md`. This file is what that call would cost to reverse.

The local cache is committed anyway, which is a separate decision from which arm the
notebook uses. It carries no licensing question -- it is our own inference -- and without
it the comparison above cannot be rerun by anyone who does not hold the 6.8 GB pickles.
Shipping it is what lets the claim "0.03 to 0.04 lower" be checked rather than taken.

## Files

| | |
|---|---|
| `docs/local_features_pair_block.json` | both penalty curves, the paired intervals, and the per-complex diagnostic |
| `pair_block_local.npz` | the local 128-wide block, 5,326 rows, 1.1 MB -- tracked, so the measurement above can be rerun without the 6.8 GB pickles. It is a second arm, not a second copy of the model: nothing in the demo notebook reads it |
| `pair_block_local.py` | builds it from the local extraction; needs `reproduction/`'s inputs |
| `reproduction/` | the full-reader producer swap this extends |
