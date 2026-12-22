# Published figures quoted beside ours

Three of our numbers are shown next to figures we did not measure. This file records
where each of those figures comes from, under which protocol it was produced, and what it
can and cannot be compared with. Every value here was read from the publisher's own
article page on 2026-12-22, from the table text itself rather than a digest. Nothing in
this file is our measurement; §3.3 of [`../RESULTS.md`](../RESULTS.md) holds ours.

## PreFold-dG — *Bioinformatics* 42(Suppl. 2), btag489 (2026)

Table 2, the PreFold-dG row (the paper prints four decimals):

| | printed | ours, clean-room (§3.3) |
|---|---|---|
| per-structure PCC | 0.6109 | 0.622 |
| per-structure SRCC | 0.5732 | 0.597 |
| overall PCC | 0.7500 | 0.744 |
| AUROC | 0.7901 | 0.798 |
| RMSE | **1.6023** | not measured |

Table 4 repeats the ΔΔG row at three decimals (0.611 / 0.573 / 0.750, RMSE 1.602) and adds
the absolute-ΔG row, whose RMSE is **1.719** and whose overall PCC is 0.711. The 1.72
already quoted in §3.4 is that ΔG-task figure, not the ΔΔG one.

**Protocol, verbatim (§3.1.1):** *"[Luo et al. (2023)] proposed a 3-fold cross-validation
scheme that partitions data such that all mutations belonging to the same PDB entry fall
into the same fold."* and *"We compared PreFold-dG with existing methods under this
protocol in Table 2 and Table S3."* So this row and our `rdenet` row are the same split
rule.

The 56% leakage of that rule is **not** from this paper — it has no §4.2 (its Section 4 is
the Conclusion, with no subsections) and prints no leakage figure anywhere. The 56% is
Bushuiev et al., arXiv:2404.10457, §3.1: *"iDist identifies 0% leakage compared to 56%
leakage with a PPI code-based split (Luo et al., 2023)"*. Since this row and our `rdenet`
row use that same Luo split, the figure applies to both. Checked against both full texts
on 2026-12-22.

**Cohort size, verbatim (§2.3):** *"After filtering and calibration, the final dataset
contains 5817 entries across 334 unique complexes."* The 5,731 / 333 quoted throughout
this repository is that set minus 1KBH (86 variants), which `rdenet.csv` assigns no fold
and `main.py`'s `train_folds` therefore drops — so it is what the published head was
trained on, not what the paper reports.

**No parameter count is printed.** The 58.4M quoted here is ours, counted from the
released checkpoint. The paper gives training configuration in Table S2 and states no
figure in the main text.

**HER2 set size, verbatim (§2.2):** *"This dataset contains 417 mutations on antibody
variants targeting HER2, all derived from the 1N8Z complex."* GearBind's distributed file
carries 419 mutant rows, which is what §3.3 scores; the two counts differ by two and the
cause is not stated in either paper.

**On the PPIformer split, this paper's §3.1.2 is loose:** *"Bushuiev et al. (2024)
introduced a similarity-aware split that clusters complexes by interface structural
similarity with five held-out proteins for validation."* PPIformer's own text
(arXiv:2310.18515) says instead: *"we divide SKEMPI v2.0 into 3 cross-validation folds
based on the Hold_out_proteins feature, as originally proposed by the dataset authors."*
The interface-similarity work in that paper is the deduplication of the unlabelled PPIRef
data, not the SKEMPI fold assignment. Our manuscript follows PPIformer's own description,
so do not "correct" it back to PreFold-dG's phrasing.

**Per-structure definition, verbatim (§3.1):** *"we additionally report macro-average
per-structure PCC and SRCC, computed within each PDB group with at least 10 data points,
consistently to prior studies."* — the same `MIN_GROUP = 10` rule as ours.

**Correction notice** *Bioinformatics* 42(12), btag850: editorial only. It reassigns an
author note ("Work done during an internship at LG AI Research") from two authors to one.
No table, figure, number or protocol changes.

## Pythia-PPI — *National Science Review* 12(6), nwaf231 (2025)

Table 1, *"Comparison with various methods for the SKEMPI dataset."* The Pythia-PPI row:

| per-struct. PCC | per-struct. SRCC | overall PCC | overall SRCC | RMSE | MAE | AUROC |
|---|---|---|---|---|---|---|
| 0.5653 | 0.5271 | 0.7850 | 0.6365 | 1.0796 | 0.7383 | 0.7794 |

The Vanilla Pythia-PPI row is 0.4778 / 0.4486 / 0.7092 / 0.5365 / 1.2358 / 0.8496 / 0.7341.

**Protocol — and what the paper does not say.** The evaluation is 5-fold, not 3-fold: the
Fig. 2 caption reads *"calculated on predictions for models trained on the SKEMPI dataset
by 5-fold cross-validation"*, and the Results text reads *"In 5-fold cross-validation on
the SKEMPI dataset, the vanilla Pythia-PPI achieved..."* followed by 0.7092 and 0.5365,
which are exactly that row's table values. Table 1's own caption says neither. Nowhere
does the paper state that the folds are grouped by PDB entry, by complex or by protein.
**This row is therefore not a homology-controlled result and not the RDE-Network split**,
and it should not be read as one. Per-structure metrics use the same convention as ours:
averaged across groups, with groups under ten mutations discarded.

## What is comparable

- **Per-structure r**: ours and PreFold-dG are on the same split rule and the same ≥10
  group rule, so the comparison is fair as far as the split goes. Pythia-PPI differs in
  fold count and its grouping is unstated.
- **RMSE is not comparable across the three.** Neither paper prints a unit for the RMSE in
  its table. Pythia-PPI's only unit statement is in prose, about a different quantity
  (*"most predictions maintained an RMSE of <2.0 kcal/mol"*, per-structure). Our own
  blind-set RMSE is in kcal/mol; SKEMPI's native label is the log10 Kd ratio, a factor
  1.364 away. A reader who assumes a unit will be out by that factor.
- **None of these three rows is on the 586-row mmCSM-PPI blind set**, where our 0.865 is
  measured. They are context for the SKEMPI task, not a head-to-head.
