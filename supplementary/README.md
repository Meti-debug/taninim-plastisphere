# Supplementary tables

The tables themselves are published with the manuscript as Additional file 1.
This folder records which script produced each one.

| table | contents | produced by |
|---|---|---|
| S1 | PERMANOVA, dispersion (betadisper) and river-sea turnover tests | `analysis/02_beta_diversity/dispersion_turnover.R` |
| S2 | OTU discovery depth at 10,000 and 25,000 reads per library | `analysis/03_OTU/sensitivity.py` |
| S3 | FEAST attribution of the S1 water community under alternative source pools | `analysis/06_FEAST/sensitivity_analysis.R` |
| S4 | Non-marine taxa in the S1 water community | `analysis/06_FEAST/river_signature.R` |
| S5 | Pathogen attribution for the R2 plastic to S1 water scenario | computed from the FEAST output; no script deposited |

## Exploratory scripts

Two scripts produce analyses that are not reported in the manuscript and have
no corresponding supplementary table:

- `analysis/02_beta_diversity/metric_robustness.R` repeats the river-sea
  turnover tests under six distance measures.
- `analysis/06_FEAST/genus_level.R` repeats the source tracking at genus level.
- `analysis/06_FEAST/marine_site_comparison.R` compares distances from the
  river samples to the river mouth and to the reference beach.
