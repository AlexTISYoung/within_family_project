#!/usr/bin/env python3
"""Rebuild manuscript Figure 5 from compiled MCS PGI validation results."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory
from mcs_pgi_plot_policy import (
    DEFAULT_METADATA, filter_groups, filter_pgi_results, update_proband_effects,
    write_policy,
)


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_INPUT = (
    PROJECT_ROOT
    / "processed/pgi_validation_v2_mcs/review_package/mcs_v2_pgi_validation_long.csv"
)
DEFAULT_OUTPUT = PROJECT_ROOT / "processed/pgi_validation_v2_mcs/review_package"

COLORS = {
    "direct": "#007C91",
    "population": "#D55E00",
    "average_ntc": "#009E73",
    "paternal_ntc": "#5B6FB5",
    "maternal_ntc": "#B24C79",
}

COMBINED_GROUPS = [
    (
        "Anthro.",
        [
            ("height", "height", "Height"),
            ("bmi", "bmi", "BMI"),
        ],
    ),
    (
        "Cognition &\nEducation",
        [
            ("ea", "cognition", "EA PGI:\nCog. assess."),
            ("ea", "cogverb", "EA PGI:\nWord activity"),
            ("ea", "ea", "EA PGI:\nGCSE score"),
            ("cognition", "cognition", "Cognitive\nperformance"),
        ],
    ),
    ("Socio-\neconomic", [("hhincome", "hhincome", "Household\nincome")]),
    (
        "Fertility &\nSexual Dev.",
        [("agemenarche", "agemenarche", "Age at\nmenarche")],
    ),
    ("Health", [("health", "health", "Self-rated\nhealth")]),
    (
        "Personality,\nWell-being\n& Skills",
        [
            ("neuroticism", "neuroticism", "Neuroticism"),
            ("extraversion", "extraversion", "Extraversion"),
            ("swb", "swb", "Subjective\nwell-being"),
        ],
    ),
    (
        "Psychiatric",
        [
            ("depsymp", "depsymp", "Depressive\nsymptoms"),
            ("adhd", "adhd", "ADHD"),
        ],
    ),
    (
        "Substance\nuse",
        [
            ("eversmoker", "eversmoker", "Ever smoked\n(log odds)"),
            ("cannabis", "cannabis", "Cannabis use"),
            ("dpw", "dpw", "Drinks per week"),
        ],
    ),
]

COMBINED_GROUP_GAP = 0.0


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--effective-n-metadata", type=Path, default=DEFAULT_METADATA)
    parser.add_argument("--min-direct-neff", type=float, default=5000)
    parser.add_argument("--rerun-raw-root", type=Path,
                        help="Use current proband coefficients and model-based SEs from rerun outputs")
    return parser.parse_args()


def apply_style(axis):
    axis.set_axisbelow(True)
    axis.grid(axis="x", color="#D9E0E3", linewidth=0.8)
    axis.axvline(0, color="#30383B", linewidth=1.0, zorder=1)
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.spines["left"].set_color("#687579")
    axis.spines["bottom"].set_color("#687579")
    axis.tick_params(colors="#273236", labelsize=9)
    axis.xaxis.label.set_color("#273236")
    axis.yaxis.label.set_color("#273236")


def save_figure(figure, output_dir, stem):
    figure.savefig(output_dir / (stem + ".pdf"), bbox_inches="tight")
    figure.savefig(output_dir / (stem + ".svg"), bbox_inches="tight")
    figure.savefig(output_dir / (stem + ".png"), dpi=300, bbox_inches="tight")
    plt.close(figure)


def select_combined_results(results, weight_type, groups=None):
    selected = results[results["weight_type"] == weight_type]
    rows = []
    y_position = 0.0
    for group_label, group_rows in (COMBINED_GROUPS if groups is None else groups):
        for pgi_code, validation_code, display_name in group_rows:
            match = selected[
                (selected["pgi_code"] == pgi_code)
                & (selected["validation_code"] == validation_code)
            ]
            if len(match) != 1:
                raise ValueError(
                    "Expected one result for {} / {} / {}; found {}".format(
                        pgi_code, validation_code, weight_type, len(match)
                    )
                )
            row = match.iloc[0].copy()
            row["display_name"] = display_name
            row["group_label"] = group_label
            row["y_position"] = y_position
            rows.append(row)
            y_position += 1.0
        y_position += COMBINED_GROUP_GAP
    return pd.DataFrame(rows).reset_index(drop=True)


def combined_group_spans(groups=None):
    spans = []
    y_position = 0.0
    for group_label, group_rows in (COMBINED_GROUPS if groups is None else groups):
        first = y_position
        last = first + len(group_rows) - 1
        spans.append((group_label, first - 0.43, last + 0.43))
        y_position = last + 1.0 + COMBINED_GROUP_GAP
    return spans


def plot_combined_pgis(results, output_dir, groups=None):
    panel_data = [
        ("DGE-based PGI", select_combined_results(results, "direct", groups)),
        (
            "Population-effect-based PGI",
            select_combined_results(results, "population", groups),
        ),
    ]
    combined = pd.concat([data for _, data in panel_data], ignore_index=True)
    lower = min(
        (combined["delta"] - 1.96 * combined["delta_se"]).min(),
        (combined["beta"] - 1.96 * combined["beta_se"]).min(),
    )
    upper = max(
        (combined["delta"] + 1.96 * combined["delta_se"]).max(),
        (combined["beta"] + 1.96 * combined["beta_se"]).max(),
    )
    padding = 0.04 * (upper - lower)

    figure, axes = plt.subplots(
        1,
        2,
        figsize=(13.2, 9.2 + (len(panel_data[0][1]) - 17) * .35),
        sharey=True,
        gridspec_kw={"wspace": 0.07},
    )
    specifications = [
        ("delta", "delta_se", -0.13, "Direct effect", COLORS["direct"], "o"),
        (
            "beta",
            "beta_se",
            0.13,
            "Population effect",
            COLORS["population"],
            "s",
        ),
    ]

    for axis, (title, selected) in zip(axes, panel_data):
        y = selected["y_position"].to_numpy(dtype=float)
        for index, y_value in enumerate(y):
            if index % 2 == 0:
                axis.axhspan(y_value - 0.43, y_value + 0.43, color="#F4F7F8", zorder=0)
        for estimate, se, offset, label, color, marker in specifications:
            axis.errorbar(
                selected[estimate],
                y + offset,
                xerr=1.96 * selected[se],
                fmt=marker,
                color=color,
                ecolor=color,
                markersize=5.2,
                markeredgecolor="white",
                markeredgewidth=0.6,
                elinewidth=1.15,
                capsize=2.4,
                label=label,
                zorder=3,
            )
        axis.set_xlim(lower - padding, upper + padding)
        axis.set_title(title, loc="center", fontsize=11.5, fontweight="semibold", pad=12)
        axis.set_xlabel("")
        apply_style(axis)

    axes[0].set_yticks(panel_data[0][1]["y_position"])
    axes[0].set_yticklabels(panel_data[0][1]["display_name"])
    for label in axes[0].get_yticklabels():
        label.set_linespacing(0.92)
    axes[0].invert_yaxis()
    axes[1].tick_params(axis="y", left=False, labelleft=False)
    axes[1].spines["left"].set_visible(False)

    group_transform = blended_transform_factory(axes[1].transAxes, axes[1].transData)
    for group_label, lower_y, upper_y in combined_group_spans(groups):
        axes[1].add_patch(
            Rectangle(
                (1.035, lower_y),
                0.18,
                upper_y - lower_y,
                transform=group_transform,
                clip_on=False,
                facecolor="#F7F9FA",
                edgecolor="#CBD7DD",
                linewidth=0.8,
                zorder=0,
            )
        )
        axes[1].text(
            1.125,
            0.5 * (lower_y + upper_y),
            group_label,
            transform=group_transform,
            ha="center",
            va="center",
            fontsize=7.8,
            fontweight="semibold",
            color="#33465A",
            linespacing=0.95,
            clip_on=False,
        )

    for axis in axes:
        axis.legend(loc="upper center", bbox_to_anchor=(.5, -.06), frameon=False,
                    ncol=2, fontsize=9, handletextpad=.5, columnspacing=1.5)
    figure.supxlabel("Model coefficient (95% CI)", x=0.51, y=0.043, fontsize=10)
    figure.text(
        0.51,
        0.019,
        "Continuous outcomes: SD units; ever smoked: log odds",
        ha="center",
        va="center",
        fontsize=8.4,
        color="#4B585C",
    )
    figure.subplots_adjust(left=0.18, right=0.84, top=0.94, bottom=0.18)
    fields = ["pgi_code", "validation_code", "weight_type", "display_name", "group_label",
              "y_position", "discovery_dge_effective_n", "delta", "delta_se", "beta", "beta_se",
              "sample_n", "delta_source_file", "delta_source_sha256", "beta_source_file", "beta_source_sha256"]
    plot_data = combined[[field for field in fields if field in combined]].copy()
    for estimate, se in (("delta", "delta_se"), ("beta", "beta_se")):
        plot_data[estimate + "_ci_lower"] = plot_data[estimate] - 1.96 * plot_data[se]
        plot_data[estimate + "_ci_upper"] = plot_data[estimate] + 1.96 * plot_data[se]
    plot_data.to_csv(output_dir / "combined_pgi_plot.data.tsv", sep="\t", index=False)
    save_figure(figure, output_dir, "combined_pgi_plot")


def main():
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "ps.fonttype": 42, "svg.fonttype": "none"})
    results = pd.read_csv(args.results)
    selected, policy = filter_pgi_results(results, args.effective_n_metadata, args.min_direct_neff,
                                         figure_kind="effects")
    if args.rerun_raw_root is not None:
        selected = update_proband_effects(selected, args.rerun_raw_root)
        policy["rerun_raw_root"] = args.rerun_raw_root.name
        policy["coefficient_se_method"] = "Model-based SEs from each rerun, including logistic mixed models for ever-smoker."
    groups = filter_groups(COMBINED_GROUPS, selected)
    plot_combined_pgis(selected, args.output_dir, groups)
    write_policy(args.output_dir, "combined_pgi_plot", policy, args.results, groups)
    caption = (
        "Out-of-sample polygenic prediction in MCS. The two panels show DGE-based "
        "and population-effect-based PGIs. Direct and population coefficients with "
        "95% confidence intervals are shown for {} phenotypes with discovery median "
        "DGE effective N >= {:g}. The full European-ancestry discovery meta-analysis "
        "effective N is used, not the MCS validation sample size. The EA PGI retains "
        "all three outcomes: cognitive assessment, word activity, and GCSE score, "
        "giving {} phenotype/outcome comparisons. Continuous-outcome coefficients "
        "are standardized; ever-smoker coefficients are log odds.\n"
    ).format(policy["retained_pgi_count"], args.min_direct_neff, policy["retained_comparison_count"])
    (args.output_dir / "combined_pgi_plot.legend.txt").write_text(caption)
    print("Wrote manuscript Figure 5 for {} phenotypes to {}".format(policy["retained_pgi_count"], args.output_dir))


if __name__ == "__main__":
    main()
