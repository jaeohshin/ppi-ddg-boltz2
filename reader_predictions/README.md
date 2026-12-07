# Our model's out-of-fold predictions

The 128-feature pair-block ridge, refitted from scratch under each split and scored
out of fold, one row per variant. These are the predictions behind the
`pair block (128 feat.)` column of `pair_block_scores.json`, saved so that the demo
notebook can plot them without the 6.8 GB feature pickles.

| | |
|---|---|
| `reader_rdenet.csv.gz` | 5,731 variants, penalty alpha 56.2, per-structure PCC 0.5890 |
| `reader_hom99.csv.gz` | 5,731 variants, alpha 100, per-structure PCC 0.5784 |
| `reader_holdoutprot.csv.gz` | 5,731 variants, alpha 562.3, per-structure PCC 0.5759 |
| `SHA256SUMS` | digests of the **decompressed** files |
| `METADATA.json` | the penalty and the score each file reproduces |

Columns are `pdb`, `mut_id`, `fold`, `true_ddg`, `pred_ddg`, matching
`head_predictions/` so the two can be joined row for row.

**The labels are not energies.** `true_ddg` is log10(Kd of the mutant) − log10(Kd of
the wild type). Multiply by 1.364 for kcal/mol. Correlations are unaffected.

Each file is the penalty this repository quotes for that split, which is the argmax of
`pair_block_scores.json`'s 37-point curve. One penalty per split, not the whole grid.

## Regenerating them

Needs `pair_block.npz`, the 128-wide cache. The fit is closed form -- one Cholesky
factorisation per fold -- so it takes about four seconds a split and returns the same
numbers every time.

The committed files reproduce `pair_block_scores.json` to the digit: 0.5890, 0.5784 and
0.5759 against that file's `best` entry for each split. The demo notebook refits one
split live and checks exactly this.
