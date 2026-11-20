#!/usr/bin/env python3
"""Render manuscript Figure 1 from validated aggregate result tables.

The upstream collector and simulation compiler validate the fitted models. This
renderer selects the submitted rows and preserves their estimates and errors.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import tempfile

from manuscript_helpers import (
    PRIMARY, ROOT, SHORT_NAMES, CATEGORIES, Z, read, sha, write_json,
)
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "within-family-figure1-mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

SELECTED = [
    ("A1", "direct_only", "DGE-only control"),
    ("A2", "assortative_mating", "AM (r = 0.50)"),
    ("A3", "ige_positive", "Positive IGEs\n(r = +0.50)"),
    ("A4", "ige_negative", "Negative IGEs\n(r = −0.50)"),
    ("A6", "above_median_ascertainment", "Asc. + IGEs\n(r = 0)"),
    ("B3", "height_selection", "SS (h₀² = 0.8)"),
    ("C2", "stratification", "PS"),
    ("D3", "p0_s1_a0", "SS (h₀² = 0.5)"),
    ("D4", "p1_s1_a0", "PS + SS"),
    ("D7", "p0_s1_a1", "SS + Asc."),
]
COMPACT_PHENOTYPES = {
    "nonhdl": "Non-HDL chol.", "bpd": "DBP",
    "ea": "Educational\nattainment", "cognition": "Cognitive\nperformance",
    "hhincome": "Household\nincome", "nchildren": "Number of\nchildren",
    "aafb": "Age at first\nbirth (women)", "agemenarche": "Age at\nmenarche",
    "hayfever": "Allergic\nrhinitis", "morningperson": "Morning\nperson",
    "swb": "Subjective\nwell-being", "depsymp": "Depressive\nsymptoms",
    "dpw": "Drinks/week",
}


def boolean_column(values, name):
    mapping = {"true": True, "false": False, "1": True, "0": False}
    normalized = values.astype(str).str.lower()
    if not normalized.isin(mapping).all():
        raise ValueError(f"Invalid or missing boolean values in {name}")
    return normalized.map(mapping).astype(bool)


def collect_empirical(path):
    data = read(path)
    values = [column for metric in PRIMARY for column in (metric, metric + "_se")]
    required = ["phenotype_code", "phenotype", "category", "n_eff_median_direct",
                "dn_covariance_boundary"] + values
    if missing := set(required) - set(data.columns):
        raise ValueError(f"Empirical table lacks columns: {sorted(missing)}")
    if data.phenotype_code.isna().any() or data.phenotype_code.duplicated().any():
        raise ValueError("Empirical phenotype codes must be unique and nonmissing")
    if not data.category.isin(CATEGORIES).all():
        raise ValueError("Empirical table contains unknown phenotype categories")
    # Export only manuscript inputs, never incidental upstream source-path fields.
    optional = [column for column in ("n_cohorts", "n_eff_median_population") if column in data]
    data = data[required + optional].copy()
    data["eligible_effective_n"] = data.n_eff_median_direct >= 5000
    # Below-threshold rows retain metadata only; no fit or boundary flag is inferred.
    data["full_dn_singular"] = False
    data.loc[data.eligible_effective_n, "full_dn_singular"] = boolean_column(
        data.loc[data.eligible_effective_n, "dn_covariance_boundary"], "dn_covariance_boundary")
    data["all_display_estimates_and_ses_finite"] = np.isfinite(data[values]).all(axis=1)
    se_columns = [metric + "_se" for metric in PRIMARY]
    if (data[se_columns] < 0).any().any():
        raise ValueError("Standard errors cannot be negative")
    data["include_in_figure"] = (data.eligible_effective_n & ~data.full_dn_singular &
                                 data.all_display_estimates_and_ses_finite)
    reasons = []
    for row in data.itertuples():
        reason = []
        if not row.eligible_effective_n:
            reason.append("Median DGE effective N < 5000")
        if row.full_dn_singular:
            reason.append("Singular full-sample DGE/average-NTC covariance")
        if not row.all_display_estimates_and_ses_finite:
            reason.append("Undefined displayed estimate or SE")
        reasons.append("; ".join(reason))
    data["exclusion_reason"] = reasons
    included = data.loc[data.include_in_figure].copy()
    included["category"] = pd.Categorical(included.category, categories=CATEGORIES, ordered=True)
    included = included.sort_values(["category", "n_eff_median_direct"], ascending=[True, False])
    return included, data.loc[~data.include_in_figure].copy()


def collect_simulations(path):
    data = read(path)
    required = {"id", "scenario", "metric", "mean_estimate", "monte_carlo_se",
                "n_replicates", "full_dn_singular_replicates", "undefined_by_model"}
    if missing := required - set(data.columns):
        raise ValueError(f"Simulation table lacks columns: {sorted(missing)}")
    selected_ids = [sid for sid, _, _ in SELECTED]
    data = data.loc[data.id.isin(selected_ids)].copy()
    if data.duplicated(["id", "metric"]).any():
        raise ValueError("Duplicate scenario/metric rows in simulation table")
    data["undefined_by_model"] = boolean_column(data.undefined_by_model, "undefined_by_model")
    rows = []
    for order, (sid, scenario, label) in enumerate(SELECTED):
        group = data.loc[data.id == sid]
        if set(group.metric) != set(PRIMARY) or len(group) != len(PRIMARY):
            raise ValueError(f"Scenario {sid} must contain exactly the three primary metrics")
        if not (group.scenario == scenario).all():
            raise ValueError(f"Scenario ID/name mismatch for {sid}; expected {scenario}")
        if not (group.n_replicates == 5).all():
            raise ValueError(f"Scenario {sid} requires five replicates")
        counts = group.full_dn_singular_replicates
        if not (np.isfinite(counts) & (counts >= 0) & (counts <= 5) & (counts % 1 == 0)).all():
            raise ValueError(f"Invalid singular-replicate counts for {sid}")
        if counts.nunique() != 1:
            raise ValueError(f"Singularity is a fit property and must agree across metrics for {sid}")
        for metric in PRIMARY:
            row = group.loc[group.metric == metric].iloc[0]
            undefined = sid == "A1" and metric == "r_direct_avg_NTC"
            if bool(row.undefined_by_model) != undefined:
                raise ValueError(f"Unexpected undefined-by-model flag for {sid}/{metric}")
            estimate, se = float(row.mean_estimate), float(row.monte_carlo_se)
            if undefined:
                if not (np.isnan(estimate) and np.isnan(se)):
                    raise ValueError("DGE-only NTC correlation must be undefined in compiler output")
            elif not (np.isfinite(estimate) and np.isfinite(se) and se >= 0):
                raise ValueError(f"Invalid simulation estimate or Monte Carlo SE for {sid}/{metric}")
            rows.append(dict(id=sid, scenario=scenario, label=label, order=order, metric=metric,
                             estimate=estimate, interval_se=se, n_replicates=5,
                             full_dn_singular_replicates=int(row.full_dn_singular_replicates),
                             undefined_by_model=undefined))
    return pd.DataFrame(rows)


def figure_data(empirical, simulation):
    rows, groups, cursor = [], [], 0.0
    selected = simulation.loc[simulation.metric.isin(PRIMARY)].sort_values("order")
    for sid, _, label in SELECTED:
        height = 1.5 if "\n" in label else 1.0
        y = cursor + height / 2
        for row in selected.loc[selected.id == sid].itertuples():
            rows.append(dict(entity="Simulation", category="Simulations", identifier=sid,
                             scenario=row.scenario, label=row.label, y=y, metric=row.metric,
                             estimate=row.estimate, interval_se=row.interval_se,
                             se_type="Monte Carlo SE", full_dn_singular=bool(row.full_dn_singular_replicates),
                             n_boundary_replicates=row.full_dn_singular_replicates,
                             n_replicates=5, undefined_by_model=row.undefined_by_model))
        cursor += height
    groups.append(("Simulations", 0, cursor))
    cursor += .85
    for category, frame in empirical.groupby("category", observed=True, sort=False):
        start = cursor
        for _, row in frame.iterrows():
            label = COMPACT_PHENOTYPES.get(row.phenotype_code, SHORT_NAMES.get(row.phenotype, row.phenotype))
            height = 1.5 if "\n" in label else 1.0
            y = cursor + height / 2
            for metric in PRIMARY:
                rows.append(dict(entity="Phenotype", category=str(category), identifier=row.phenotype_code,
                                 scenario="", label=label, y=y,
                                 metric=metric, estimate=row[metric], interval_se=row[metric + "_se"],
                                 se_type="Jackknife SE", full_dn_singular=False, n_boundary_replicates=0,
                                 n_replicates=np.nan, undefined_by_model=False))
            cursor += height
        groups.append((str(category), start, cursor))
        cursor += .65
    data = pd.DataFrame(rows)
    data["ci_low"] = data.estimate - Z * data.interval_se
    data["ci_high"] = data.estimate + Z * data.interval_se
    assert len(data) == 102
    assert data.loc[data.entity == "Simulation", "identifier"].drop_duplicates().tolist() == [s[0] for s in SELECTED]
    return data, groups, cursor - .65


def make_figure(out, data, groups, ymax):
    # The limit rule is determined by the other empirical traits, not simulations.
    metric = PRIMARY[2]
    others = data.loc[(data.entity == "Phenotype") & (data.identifier != "hhincome") & (data.metric == metric)]
    assert len(others) == 23
    ratio_limits = (float(np.floor(10 * others.ci_low.min()) / 10),
                    float(np.ceil(10 * others.ci_high.max()) / 10))
    assert ratio_limits == (.5, 2.1)
    limits = [(0.35, 1.10), (-1.10, 1.10), ratio_limits]
    data["axis_low"] = data.metric.map(dict(zip(PRIMARY, [x[0] for x in limits])))
    data["axis_high"] = data.metric.map(dict(zip(PRIMARY, [x[1] for x in limits])))
    data["estimate_off_scale"] = (data.estimate < data.axis_low) | (data.estimate > data.axis_high)
    data["interval_clipped"] = (data.ci_low < data.axis_low) | (data.ci_high > data.axis_high)
    assert data.loc[data.estimate_off_scale, "identifier"].tolist() == ["hhincome"]
    colors = {"Phenotype": "#3C5488", "Simulation": "#E64B35"}
    titles = ["A  DGE–pop.\ncorrelation", "B  DGE–NTC\ncorrelation", "C  Pop./DGE\nRMS ratio"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
                         "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, axes = plt.subplots(1, 3, figsize=(9.7, 11.6), sharey=True)
    fig.subplots_adjust(left=.15, right=.89, bottom=.17, top=.905, wspace=.10)
    labels = data.drop_duplicates("y").sort_values("y")
    group_names = {"Cognition and Education": "Cognition &\neducation",
                   "Fertility and Sexual Development": "Fertility &\nsexual development",
                   "Personality, Well-Being and Skills": "Personality,\nwell-being & skills",
                   "Substance use": "Substance\nuse"}
    for index, (axis, metric, title, (xmin, xmax)) in enumerate(zip(axes, PRIMARY, titles, limits)):
        axis.set_xlim(xmin, xmax)
        axis.set_ylim(ymax + .2, -.2)
        axis.set_title(title, fontsize=9, weight="bold", pad=12,
                       bbox=dict(facecolor="#E9EDF1", edgecolor="#C9CED4", boxstyle="square,pad=0.8"))
        axis.axvline(0 if index == 1 else 1, color="#252525", lw=.7, ls=(0, (4, 3)), zorder=1)
        axis.set_yticks(labels.y)
        axis.set_yticklabels(labels.label, fontsize=7.6, linespacing=1.05, va="center")
        axis.tick_params(axis="y", length=0, pad=6)
        axis.tick_params(axis="x", labelsize=7)
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#E7EAED", lw=.5)
        for spine in axis.spines.values():
            spine.set_color("#C9CED4")
        for group_index, (category, start, end) in enumerate(groups):
            if category == "Simulations":
                axis.axhspan(start + .03, end - .03, color="#FFF7F3", zorder=0)
            elif group_index % 2 == 0:
                axis.axhspan(start + .03, end - .03, color="#F7F9FB", zorder=0)
            if group_index:
                axis.axhline(start - .34, color="#C9CED4", lw=.5)
            if index == 2:
                axis.text(1.035, (start + end) / 2, group_names.get(category, category),
                          transform=axis.get_yaxis_transform(), fontsize=6.5,
                          ha="left", va="center", color="#3C454D", weight="bold")
        for row in data.loc[data.metric == metric].itertuples():
            if not np.isfinite(row.estimate):
                assert row.identifier == "A1" and row.undefined_by_model
                axis.text((xmin + xmax) / 2, row.y, "NA", color="#9099A3", fontsize=7,
                          style="italic", ha="center", va="center")
                continue
            color = colors[row.entity]
            assert np.isfinite(row.interval_se)
            lo, hi = max(xmin, row.ci_low), min(xmax, row.ci_high)
            if hi >= lo:
                axis.plot([lo, hi], [row.y, row.y], color=color, lw=.85, zorder=2)
            for bound, crossed, direction in [(xmin, row.ci_low < xmin, 1), (xmax, row.ci_high > xmax, -1)]:
                if crossed:
                    axis.annotate("", xy=(bound, row.y), xytext=(bound + direction * .055 * (xmax - xmin), row.y),
                                  arrowprops=dict(arrowstyle="->", lw=.85, color=color), zorder=3)
            if row.estimate_off_scale:
                # No displaced/clamped marker: retain the numerical estimate explicitly.
                assert row.identifier == "hhincome" and index == 2
                axis.text(xmax - .055 * (xmax - xmin), row.y - .10, f"{row.estimate:.2f} →",
                          color=color, fontsize=7.2, weight="bold", ha="right", va="bottom",
                          bbox=dict(facecolor="white", edgecolor="none", pad=.5), zorder=5)
            else:
                axis.plot(row.estimate, row.y, marker="o" if row.entity == "Phenotype" else "D", ms=3.6,
                          mec=color, mew=.8, mfc="white" if row.full_dn_singular else color, ls="none", zorder=4)
        axis.set_xticks([.4, .6, .8, 1] if index == 0 else [-1, 0, 1] if index == 1 else [.5, 1, 1.5, 2])
        axis.set_xlabel("Estimate", fontsize=8)
    handles = [Line2D([], [], color=colors["Phenotype"], marker="o", ms=4, lw=.8,
                      label="Phenotypes\n±1.96 jackknife SE"),
               Line2D([], [], color=colors["Simulation"], marker="D", ms=4, lw=.8,
                      label="Simulation means\n±1.96 MCSE"),
               Line2D([], [], color=colors["Simulation"], marker="D", mfc="white", ms=4, lw=.8,
                      label="Hollow simulation: ≥1 singular\nfull-fit DGE/NTC covariance")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52, .985),
               ncol=3, fontsize=7.4, frameon=False)
    caption = ("DGE, direct genetic effect; NTC, average non-transmitted coefficient; pop., population; IGE, indirect genetic effect.\n"
               "AM, assortative mating; SS, stabilizing selection; PS, population stratification; Asc., above-median ascertainment.\n"
               "DBP, diastolic blood pressure; chol., cholesterol; MCSE, Monte Carlo SE. Population effect = DGE + NTC.\n"
               "SS (h₀²=0.8): fixed Vₛ=30 (nominal phenotype units); other SS scenarios: h₀²=0.5, fixed Vₛ=30Vₚ,₀.\n"
               "Vₚ,₀ is initial realized phenotype variance. IGE labels give causal direct–indirect r; the AM label gives mate r.\n"
               "Phenotypes: median DGE effective N ≥5,000, nonsingular full-fit DGE/NTC covariance and finite estimates/SEs; simulations: five replicates.\n"
               "RMS ratio = √[Var(pop.)/Var(DGE)]. Household income is off scale (2.53); axis limits use the other traits’ intervals.\n"
               "Arrows mark intervals beyond the axes. DGE-only NTC correlation is undefined by model (NA).")
    fig.text(.04, .025, caption, fontsize=6.7, color="#3C454D", linespacing=1.5)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = [t.get_window_extent(renderer) for t in axes[0].get_yticklabels()]
    gaps = [(above.y0 - below.y1) * 72 / fig.dpi for above, below in zip(boxes, boxes[1:])]
    assert min(gaps) >= 2.0, f"Overcrowded row labels: minimum gap {min(gaps):.2f} pt"
    assert min(b.x0 for b in boxes) >= 0, "Row labels extend outside canvas"
    stem = out / "figures/coherent_selected_scenarios_phenotypes"
    stem.parent.mkdir(exist_ok=True)
    for suffix in ["pdf", "png", "svg"]:
        fig.savefig(str(stem) + "." + suffix, bbox_inches="tight", dpi=240)
    plt.close(fig)
    return stem, dict(rms_axis_limits=list(ratio_limits),
                      rms_limit_source="95% intervals of the other 23 displayed phenotypes, rounded outward to 0.1",
                      other_traits_interval_range=[float(others.ci_low.min()), float(others.ci_high.max())],
                      off_scale_estimate="Household income; label and arrow, no clamped point",
                      figure_width_inches=9.7,
                      row_label_font_points=7.6, minimum_row_label_gap_points=min(gaps),
                      maximum_row_label_width_points=max(b.width for b in boxes) * 72 / fig.dpi,
                      scenario_ids_in_display_labels=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--empirical-results", type=Path,
                        default=ROOT / "results/manuscript/covariance/empirical_results.tsv")
    parser.add_argument("--simulation-results", type=Path,
                        default=ROOT / "results/manuscript/simulations/primary_results.tsv")
    parser.add_argument("--output", type=Path, default=ROOT / "results/manuscript/figure_1")
    args = parser.parse_args()
    included, excluded = collect_empirical(args.empirical_results)
    if len(included) != 24:
        raise ValueError(f"Submitted Figure 1 requires 24 eligible nonsingular traits; found {len(included)}")
    summary = collect_simulations(args.simulation_results)
    data, groups, ymax = figure_data(included, summary)
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    stem, axis_audit = make_figure(out, data, groups, ymax)
    designs = summary[["id", "scenario", "label", "order"]].drop_duplicates()
    for name, table in dict(phenotypes_included=included, phenotypes_excluded=excluded,
                            simulation_summary=summary, scenario_selection=designs, figure_data=data).items():
        table.to_csv(out / (name + ".tsv"), sep="\t", index=False, na_rep="NA")
    source = lambda path: dict(file_name=Path(path).name, sha256=sha(path))
    eligible = int(included.eligible_effective_n.sum() + excluded.eligible_effective_n.sum())
    manifest = dict(complete=True, created_utc=datetime.now(timezone.utc).isoformat(),
                    figure_phenotypes=len(included), table_eligible_phenotypes=eligible,
                    singular_eligible_phenotypes=int((excluded.eligible_effective_n & excluded.full_dn_singular).sum()),
                    selected_scenario_ids=[row[0] for row in SELECTED], metrics=PRIMARY,
                    estimates_and_standard_errors_unchanged=True, no_analysis_refits=True,
                    input_validation="Fitted models are validated by the upstream collector and simulation compiler; this renderer validates table schema and selection.",
                    empirical_source=source(args.empirical_results), simulation_source=source(args.simulation_results),
                    generator=source(__file__), figures={suffix: source(str(stem) + "." + suffix)
                                                       for suffix in ("pdf", "png", "svg")},
                    **axis_audit)
    write_json(out / "manifest.json", manifest)
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
