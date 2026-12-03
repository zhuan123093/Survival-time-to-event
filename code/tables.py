"""Export the simulation tables at the precision used in the paper."""

import argparse
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def export_tables(results):
    output = results / "tables"
    output.mkdir(exist_ok=True)
    tests = pd.read_csv(results / "summary.csv")
    cox = pd.read_csv(results / "cox_summary.csv")
    alternative = pd.read_csv(results / "studentization.csv")
    normal = tests.loc[tests.experiment.eq("normal")]
    cre = normal.loc[normal.design.eq("CRE") & normal.n.eq(100)]
    car = normal.loc[normal.design.eq("CAR")]
    subgroup_cre = tests.loc[tests.experiment.eq("subgroup") & tests.design.eq("CRE")]
    subgroup_car = tests.loc[tests.experiment.eq("subgroup") & tests.design.eq("CAR")]
    subgroup_cox = cox.loc[cox.experiment.eq("subgroup")]
    gaussian_cox = cox.loc[cox.experiment.eq("marginal_ph")]

    def rejections(rows):
        return rows.assign(rejection_percent=rows.rate.map(lambda x: f"{100*x:.2f}"))[
            ["group", "n", "ratio", "scope", "p", "method", "rejection_percent"]]

    def intervals(rows):
        return rows.assign(coverage_percent=rows.coverage.map(lambda x: f"{100*x:.2f}"),
                           expected_length=rows.expected_length.map(lambda x: f"{x:.3f}"))[
            ["group", "n", "ratio", "scope", "p", "method", "coverage_percent", "expected_length"]]

    def paired(tests, cox):
        logrank = rejections(tests).rename(columns={"rejection_percent": "value"})
        hr = intervals(cox).melt(id_vars=["group", "n", "ratio", "scope", "p", "method"],
                                 var_name="metric", value_name="value")
        return pd.concat([logrank.assign(metric="rejection_percent"), hr], ignore_index=True)

    metrics = ["ols", "ols_with_ploo", "ols_with_empirical", "ploo"]
    alternative = alternative[["group", "ratio", "scope", "p", *metrics]].copy()
    for metric in metrics:
        alternative[metric] = alternative[metric].map(lambda x: f"{100*x:.2f}")
    tables = {
        "main": paired(subgroup_cre.loc[subgroup_cre.ratio.eq("1to1")],
                       subgroup_cox.loc[subgroup_cox.ratio.eq("1to1")]),
        "main-2to1": paired(subgroup_cre.loc[subgroup_cre.ratio.eq("2to1")],
                            subgroup_cox.loc[subgroup_cox.ratio.eq("2to1")]),
        "simulation-cre": rejections(cre),
        "simulation-car": rejections(car),
        "ols-ploo-studentization": alternative,
        "setting1-stratified": rejections(subgroup_car),
        "cox-hr-p25": intervals(gaussian_cox.loc[gaussian_cox.p.eq(25)]),
        "balanced-cre-preview": paired(cre.loc[cre.ratio.eq("1to1")],
                                       gaussian_cox.loc[gaussian_cox.ratio.eq("1to1") & gaussian_cox.n.eq(100)]),
    }
    for name, table in tables.items():
        table.to_csv(output / f"{name}.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    export_tables(parser.parse_args().results)
