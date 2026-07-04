# Five-Stock Failure Autopsy

Goal: take ~5 stocks from one industry and document, with proper methods,
*why* multivariate return prediction fails on them — then prove the methods
themselves work by running the identical pipeline on volatility, where
structure genuinely exists.

Script: `five_stock_failure_autopsy.R`

## Sections

| # | Question | Tool | Expected finding |
|---|----------|------|------------------|
| S1 | How much of the co-movement is one factor? | PCA + Marchenko–Pastur band | PC1 = 60–80% of variance; most other eigenvalues inside the noise band |
| S2 | What's left after the common factor? | Regress out PC1, re-correlate | Residual correlations near zero (idiosyncratic news) |
| S3 | Does VAR lag "structure" replicate? | vars::VAR per half-sample, compare p<.05 coefficients | Little/no overlap beyond chance |
| S4 | Do forecasts beat naive on returns? | fable TSCV (stretch_tsibble), VAR vs NAIVE vs MEAN | No |
| S5 | Same pipeline on squared returns | identical code, squared inputs | Yes — volatility is persistent |

## Setup

```r
install.packages(c("tidyquant", "tidyverse", "tsibble", "fable",
                   "fabletools", "feasts", "vars", "urca"))
```

Then source the script or run it section by section (recommended — S4/S5
cross-validation is the slow part, a few minutes depending on CV settings).

## Knobs (top of script)

- `TICKERS` — default oil majors; banks and semis alternatives in comments
- `DATE_FROM` — default 2018-01-01 (~8 years incl. one crisis regime)
- `CV_INIT`, `CV_STEP` — cross-validation window and refit cadence; increase
  `CV_STEP` if runtime is annoying
- `MAX_VAR_P` — max VAR lag order

## Known rough edges

- `NAIVE(vars(...))`/`MEAN(vars(...))` multivariate syntax requires a recent
  fable. If it errors, run those two benchmarks per column (univariate) and
  compare per-series RMSE against the VAR's per-series RMSE instead.
- Yahoo data via tidyquant occasionally has gaps/splits artifacts; the script
  drops non-complete rows, which is fine for this purpose.
- The Marchenko–Pastur band strictly applies to i.i.d. data; returns have fat
  tails and volatility clustering, so treat the band as a guide, not gospel.

## Interpretation guardrails

- Evaluate on **returns**, never price levels (price-level "accuracy" is the
  classic self-deception — the model just learns price[t-1]).
- S3's punchline is the *overlap count vs. chance*, not any individual p-value.
- If S4 shows the VAR winning: suspect look-ahead, alignment bugs, or an
  unusually calm sample before suspecting a market inefficiency.

Not trading advice; the design assumption of this whole exercise is that the
return forecasts will not have an edge.
