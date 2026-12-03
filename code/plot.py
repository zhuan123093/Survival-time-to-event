"""Generate the simulation figures and their plotting data."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import PercentFormatter

ROOT = Path(__file__).resolve().parents[1]
COLORS = {"lr": "#0072B2", "ols": "#D55E00", "dof": "#009E73", "loo": "#CC79A7",
          "cloo": "#E69F00", "ploo": "#7B3294", "oracle": "#333333"}
MARKERS = {"lr": "o", "ols": "o", "dof": "s", "loo": "v", "cloo": "s", "ploo": "D", "oracle": "^"}
METHODS = tuple(COLORS)
WITHOUT_OLS = tuple(m for m in METHODS if m != "ols")


def series(ax, rows, xcol, value, methods, statistic):
    levels = sorted(rows[xcol].unique())
    for method in methods:
        subset = rows.loc[rows.method.eq(method)].sort_values(xcol)
        assert subset[xcol].tolist() == levels
        ax.plot(range(len(levels)), subset[value], color=COLORS[method], marker=MARKERS[method],
                linewidth=1.8, markersize=4.5, label=rf"$\hat{{{statistic}}}_{{\mathrm{{{method}}}}}$")
    ax.set_xticks(range(len(levels)), levels)
    ax.set_xlim(-0.18, len(levels) - 0.82)
    ax.set_xlabel("$" + xcol + "$")
    ax.grid(axis="y", color="#E3E3E3", linewidth=0.6)
    ax.spines[["top", "right"]].set_visible(False)


def save(fig, axes, name, output):
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.52, 0.025),
               ncol=len(handles), frameon=False, handlelength=1.7, columnspacing=1.1)
    fig.savefig(output / f"{name}.pdf")
    fig.savefig(output / f"{name}.png", dpi=180)
    plt.close(fig)


def logrank_figures(data, output, plot_data):
    normal = data.loc[data.experiment.eq("normal")]
    jobs = [
        ("CRE_main", normal.loc[normal.design.eq("CRE") & normal.n.eq(100)], WITHOUT_OLS, "p"),
        ("CAR_main", normal.loc[normal.design.eq("CAR")], WITHOUT_OLS, "p"),
        ("BRE_appendix", normal.loc[normal.design.eq("BRE")], WITHOUT_OLS, "p"),
        ("sample_size_appendix",
         normal.loc[normal.design.eq("CRE") & normal.ratio.eq("1to1") & normal.p.eq(20)], METHODS, "n"),
        ("gamma_CRE_appendix", data.loc[data.experiment.eq("gamma")], ("lr", "dof", "ploo", "oracle"), "p"),
    ]
    for name, rows, methods, xcol in jobs:
        rows = rows.loc[rows.method.isin(methods)]
        ratios = ("1to1",) if xcol == "n" else ("1to1", "2to1")
        fig, axes = plt.subplots(len(ratios), 2, figsize=(10.5, 4.2) if xcol == "n" else (10, 7.4),
                                 squeeze=False)
        fig.subplots_adjust(left=0.085, right=0.98, top=0.94, bottom=0.19, hspace=0.38, wspace=0.24)
        records = []
        for i, ratio in enumerate(ratios):
            for j, scope in enumerate(("H0", "H1")):
                ax = axes[i, j]
                subset = rows.loc[rows.ratio.eq(ratio) & rows.scope.eq(scope)]
                assert len(subset.B.unique()) == 1
                if scope == "H0":
                    half = 1.95996398454 * np.sqrt(0.025 * 0.975 / subset.B.iloc[0])
                    ax.axhspan(0.025 - half, 0.025 + half, color="#F0F0F0")
                    ax.axhline(0.025, color="#777777", linewidth=0.9)
                series(ax, subset, xcol, "rate", methods, r"\chi")
                ax.set_ylabel("Type I error" if j == 0 else "Power")
                top = max(rows.loc[rows.scope.eq(scope), "rate"].max() * 1.1, 0.04 if j == 0 else 0.1)
                ax.set_ylim(0, top)
                ax.set_title(f"$H_{{{j}}}$" if xcol == "n" else f"{ratio.replace('to', ':')}: $H_{{{j}}}$")
                for method in methods:
                    group = subset.loc[subset.method.eq(method)].sort_values(xcol)
                    records.extend(dict(figure=name, panel=f"{ratio}_{scope}", group=r.group, p=r.p,
                                        n=r.n, method=method, value=r.rate, valid=r.valid, invalid=r.invalid)
                                   for r in group.itertuples())
        assert len(records) == len(rows)
        save(fig, axes, name, output)
        pd.DataFrame(records).to_csv(plot_data / f"{name}.csv", index=False)


def cox_figure(data, output, plot_data):
    name = "cox_HR_intervals_appendix"
    data = data.loc[data.experiment.eq("marginal_ph") & data.n.eq(100)].copy()
    data["coverage_percent"] = 100 * data.coverage
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.6))
    fig.subplots_adjust(left=0.105, right=0.98, bottom=0.18, top=0.94, wspace=0.25, hspace=0.46)
    records = []
    for i, ratio in enumerate(("1to1", "2to1")):
        rows = data.loc[data.ratio.eq(ratio)]
        for j, (metric, value, label) in enumerate((
            ("coverage", "coverage_percent", "Coverage (%)"),
            ("expected_length", "expected_length", "Expected interval length"),
        )):
            ax = axes[i, j]
            if metric == "coverage":
                half = 1.95996398454 * np.sqrt(0.95 * 0.05 / rows.B.iloc[0]) * 100
                ax.axhspan(95 - half, 95 + half, color="#F0F0F0")
                ax.axhline(95, color="#777777", linewidth=0.9)
            series(ax, rows, "p", value, METHODS, r"\lambda")
            ax.set_ylabel(label)
            ax.set_title(ratio.replace("to", ":"))
            for method in METHODS:
                subset = rows.loc[rows.method.eq(method)].sort_values("p")
                records.extend(dict(group=group, ratio=ratio, p=p, method=method, metric=metric, value=y, valid=valid)
                               for group, p, y, valid in subset[["group", "p", value, "valid"]].itertuples(
                                   index=False, name=None))
    save(fig, axes, name, output)
    pd.DataFrame(records).to_csv(plot_data / f"{name}.csv", index=False)


def survival_figure(source, output, plot_data):
    name = "counterfactual_survival_n50000"
    curves = pd.read_csv(source)
    fig, ax = plt.subplots(figsize=(7.6, 3.75), layout="constrained")
    ax.set_title(r"Counterfactual survival under $H_0$ ($n=50{,}000$)", loc="left")
    ax.step(curves.time, curves.all_control_survival, where="post", lw=1.9,
            color="#0072B2", label="All assigned to control")
    ax.step(curves.time, curves.all_treatment_survival, where="post", lw=1.9,
            color="#D55E00", linestyle="--", label="All assigned to treatment")
    ax.set(xlabel="Time since enrollment", ylabel="Survival probability",
           xlim=(0, 60), ylim=(0, 1.02))
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    ax.legend(frameon=False, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#DDDFE3", linewidth=0.7)
    ax.set_axisbelow(True)
    fig.savefig(output / f"{name}.pdf")
    fig.savefig(output / f"{name}.png", dpi=180)
    plt.close(fig)
    destination = plot_data / source.name
    if source.resolve() != destination.resolve():
        destination.write_bytes(source.read_bytes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or args.results / "figures"
    plot_data = output.parent / "plot_data"
    for folder in (output, plot_data):
        folder.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "pdf.fonttype": 42,
                         "ps.fonttype": 42})
    logrank_figures(pd.read_csv(args.results / "summary.csv"), output, plot_data)
    cox_figure(pd.read_csv(args.results / "cox_summary.csv"), output, plot_data)
    curves = args.results / "plot_data/counterfactual_survival_n50000.csv"
    if curves.exists():
        survival_figure(curves, output, plot_data)
