# ACTG175 Applications

Both analyses compare didanosine and zidovudine using data from the AIDS Clinical Trials Group Study 175. The endpoint is time to the first occurrence of a decline of at least 50% in CD4 count, an AIDS-defining event, or death. The [data README](data/README.md) identifies the dataset and documentation.

## Women with prior antiretroviral therapy

The selection rule is `gender == 0`, `str2 == 1`, and `arms %in% c(0, 3)`. There are 59 women assigned to didanosine with 16 events and 56 women assigned to zidovudine with 22 events. The analyses stratify by prior treatment duration.

| p | Adjustment variables |
| --- | --- |
| 5 | Baseline CD4 and CD8 counts, Karnofsky score, symptomatic status, and intravenous drug use history |
| 8 | Adds age, race, and zidovudine use in the 30 days before randomization |
| 10 | Adds prior treatment duration and baseline weight |

[female_logrank.csv](results/female_logrank.csv) reports the stratified log-rank results and [female_hr.csv](results/female_hr.csv) reports the stratified HR estimates and 95% Wald intervals.

## Participants with more than 52 weeks of prior treatment

This analysis compares didanosine with zidovudine among participants who received more than 52 weeks of prior antiretroviral treatment. The selection rule in ACTG175 is `strat == 3` and `arms %in% c(0, 3)`. The 434 participants include 221 assigned to didanosine with 56 events and 213 assigned to zidovudine with 92 events.

| p | Adjustment variables |
| --- | --- |
| 5 | Baseline CD4 and CD8 counts, prior treatment duration, Karnofsky score, and symptomatic status |
| 8 | Adds age, weight, and sex |
| 14 | Adds hemophilia, homosexual activity, intravenous drug use history, race, prior non-zidovudine treatment, and zidovudine use in the 30 days before randomization |

## Reproduce the analyses

From the repository root, run the following command with the R packages survival and MASS installed.

~~~sh
Rscript --vanilla application/code/run.R
~~~

[table.csv](results/table.csv) reports the scaled numerator, estimated standard deviation, and standardized statistic for six log-rank tests. LOO uses arm-specific deleted regressions with intercepts and the influence-function variance. [hr_table.csv](results/hr_table.csv) reports the unadjusted, OLS-adjusted, and PLOO-adjusted marginal HR estimates and 95% Wald intervals. The PLOO intervals use the CRE working variance for this subgroup. Results at full precision are in [test_statistics.csv](results/test_statistics.csv) and [hr_intervals.csv](results/hr_intervals.csv). Use `--output=path` to write to another directory.

The original trial is reported in [Hammer et al. (1996)](https://doi.org/10.1056/NEJM199610103351501). The BibTeX entry is in [reference.bib](reference.bib).
