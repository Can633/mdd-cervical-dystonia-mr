# Software environment as executed

Versions read directly from the console logs in `logs/`.

| Component | Version |
| :--- | :--- |
| R | 4.5.3 (2026-03-11 ucrt) |
| TwoSampleMR | 0.7.13 |
| MRPRESSO | 1.0 |
| RadialMR | 1.2.5 |
| ggplot2 | 4.0.3 |

## R packages called by the scripts

```r
TwoSampleMR    # harmonise_data(action = 2), mr(), mr_egger_regression(),
               # mr_weighted_median(), mr_weighted_mode(), mr_leaveoneout(),
               # mr_singlesnp(), mr_pleiotropy_test(), mr_heterogeneity(),
               # get_r_from_lor(), mr_presso(), directionality_test()
MRPRESSO
RadialMR
data.table
dplyr
ggplot2
readr
jsonlite
```

## Python packages called by the scripts

```python
numpy          # effect extraction and matrix assembly
pandas         # table handling
requests       # OpenGWAS API
scipy / statsmodels  # power calculations in the primary pipeline
```

## External executables

| Executable | Used for | Notes |
| :--- | :--- | :--- |
| `ldsc.py` | munge, univariate h², bivariate rG | Python 2/3 ldsc distribution from https://github.com/bulik/ldsc |
| `mixer` | univariate and bivariate causal mixture fits | built from https://github.com/precimed/mixer; LD panel built by `code/06_mixer/01_build_ldpanel.sh` |
| `plink`/`plink2` | LD clumping at r² < 0.001, 10,000 kb | any build supporting `--clump` with the 1000G EUR panel |
| `curl` | OpenGWAS retrieval fallback | |

## Reproducibility notes

- Random number generator seeds are set in the MiXeR run and in the LD score regression runs where seeds matter; the CAUSE fits use their own defaults.
- LOGODetect was run with 5,000 Monte Carlo simulations per block, a theta grid of 0.50–0.70, and sliding windows of 20–2,000 variants in steps of 20.
- The MiXeR bivariate fit stores point estimates only; the implementation as run did not produce confidence intervals for rho, so the manuscript does not quote one.
- LD score regression was run with per-variant effective sample size (mean 1,105,086 for depression), while LOGODetect was given a single scalar N of 1,330,249. This is a deliberate choice, explained in `docs/ldsc_sample_size_memo.md`.