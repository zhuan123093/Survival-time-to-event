# Covariate-Adjusted Log-Rank Tests

This repository reproduces the simulation figures and tables for covariate-adjusted log-rank tests and Wald intervals for marginal hazard ratios (HRs). It also reproduces the two ACTG175 reanalysis tables.

## Repository layout

| Path | Contents |
| --- | --- |
| [INDEX.csv](INDEX.csv) | Six figures and eight tables, linked to their data and reproduction scripts |
| [MANIFEST.csv](MANIFEST.csv) | File sizes and SHA-256 checksums |
| [code/settings.csv](code/settings.csv) | Designs, allocation ratios, hypotheses, adjustment dimensions, and replicate counts |
| `code/data.R`, `code/experiment.R`, `code/run.R` | Risk-set outcomes, data generation, and simulation or replay |
| `code/methods.R`, `code/loo.R`, `code/cox.R` | Log-rank adjustments, LOO influence-function variance, and adjusted Cox score equations |
| `code/summarize.R`, `code/tables.py`, `code/plot.py` | Simulation summaries, table entries, and plots |
| `results/raw/` | 33 RDS files of replicate-level results |
| `results/summary.csv`, `results/cox_summary.csv`, `results/studentization.csv` | Log-rank rejection rates, HR interval summaries, and alternative OLS studentization |
| `results/tables/`, `results/figures/`, `results/plot_data/` | Simulation table entries, figure PDFs and PNGs, and the data plotted in each figure |
| [application/](application/README.md) | ACTG175 analysis data, code, and table results |

## Simulation settings

The introduction compares methods in a completely randomized experiment (CRE) with two subgroups whose treatment effects differ. Adjustment uses the subgroup indicator and the first $p$ Gaussian covariates. The seeds for the subgroup experiment are recorded with the code. [Seed list](code/subgroup_seeds.csv)

The other log-rank simulations use Gaussian or standardized Gamma covariates. They cover CRE, Bernoulli randomized experiments (BRE), and stratified randomization. In the stratified experiment, each stratum contains 50 subjects from a standard-normal tertile of the first covariate, and the adjustment uses common slopes across strata. The Gaussian and Gamma log-rank experiments use an exponential event model with coefficient $0.4$ for the first 15 covariates. The additional Cox simulation generates event times with a constant marginal HR of $\exp(-0.5)$.

All simulations use entry times uniform on $[0,6]$, follow-up through the $\lceil 0.7n\rceil$-th event, and 10,000 replicates per setting. Rejection rates use a one-sided level of 0.025 and the valid replicates for each method. HR intervals are nominal 95% Wald intervals. Expected length is measured on the HR scale.

The methods are the standard log-rank test (lr), ordinary least squares adjustment (ols), degrees-of-freedom correction (dof), three leave-one-out adjustments (loo, cloo, ploo), and an oracle that uses the known covariate covariance. The loo variance is the mean squared centered influence contribution from the arm-specific deleted fits. In the stratified experiment, these fits use a separate intercept in each stratum within each arm.

## Reproduce the results

Run these commands from the repository root. R uses the survival and MASS packages. The OLS log-rank benchmark calls `RobinCar2::robin_surv()` and was verified with RobinCar2 0.2.3.9000. Python uses NumPy, pandas, and Matplotlib.

~~~sh
# Recompute the summaries and check them against the saved CSVs.
Rscript --vanilla code/summarize.R

# Regenerate the simulation table entries and figures.
python code/tables.py
python code/plot.py --output regenerated/figures

# Replay selected replicates in all settings.
Rscript --vanilla code/run.R --mode=replay

# Run setting 1 into a separate results folder.
Rscript --vanilla code/run.R --mode=run --job=1 --output=rerun

# Reproduce both ACTG175 tables.
Rscript --vanilla application/code/run.R
~~~

Omit `--job` to run every setting. Once all settings are available in `rerun`, rebuild the summaries with `Rscript --vanilla code/summarize.R --collect --output=rerun`. The table and plot scripts accept `--results=rerun`.

Use `readRDS()` to load a file from `results/raw/`. The `trials` vector lists replicate numbers. Log-rank arrays are indexed by replicate, adjustment dimension, and field. Field prefixes `u_`, `v_`, and `z_` identify numerators, variances, and standardized statistics. Cox arrays are indexed by replicate, adjustment dimension, method, and field. They contain the log-HR estimate, its standard error, the score variance, and the information. The summary CSVs report valid counts and rejection or coverage counts.
