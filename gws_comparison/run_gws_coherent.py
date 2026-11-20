#!/usr/bin/env python3
"""Apply coherent centered covariance estimation to the existing four GWS sets.

Run beside the original SNP-level inputs. Only trait-level tables, diagnostics
and publication plots are placed in export/; inputs and jackknife arrays stay
in the analysis location.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import tempfile
import time

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "fgwas-gws-coherent-mpl"))
os.environ.setdefault("NUMBA_CACHE_DIR", str(Path(tempfile.gettempdir()) / "fgwas-gws-coherent-numba"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import norm
from openpyxl.styles import Alignment, Font, PatternFill

from coherent_estimator import fit_gws_jackknife

ANALYSES = [
    ("height", "Height", 2979, "Yengo et al.; discovery overlap possible"),
    ("bmi", "BMI", 689, "Locke et al.; discovery overlap possible"),
    ("ea_23andme", "Educational attainment", 2780, "Independent 23andMe discovery"),
    ("neuroticism", "Neuroticism", 75, "Nagel et al.; discovery overlap possible"),
]
FIGURE_ORDER = ["height", "ea_23andme", "bmi", "neuroticism"]
PLOT_METRICS = ["r_direct_population", "slope_direct_on_population", "sqrt_var_ratio_population_direct"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def safe(value):
    if isinstance(value, dict):
        return {k: safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [safe(v) for v in value]
    if isinstance(value, np.generic):
        return safe(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def write_json(path, value):
    Path(path).write_text(json.dumps(safe(value), indent=2, allow_nan=False) + "\n")


def check_identities(values):
    v = dict(values)
    vd, vp, cp = v["var_direct"], v["var_population"], v["cov_direct_population"]
    if min(vd, vp) > 0:
        np.testing.assert_allclose(v["r_direct_population"], cp / np.sqrt(vd * vp), rtol=2e-10, atol=1e-12)
        np.testing.assert_allclose(v["slope_direct_on_population"] * v["slope_population_on_direct"],
                                   v["r_direct_population"] ** 2, rtol=2e-10, atol=1e-12)
        np.testing.assert_allclose(v["var_ratio_population_direct"] * v["var_ratio_direct_population"], 1., rtol=2e-10)
        np.testing.assert_allclose(v["sqrt_var_ratio_population_direct"] ** 2, v["var_ratio_population_direct"], rtol=2e-10)
        np.testing.assert_allclose(v["slope_direct_on_population"], v["r_direct_population"] * v["sqrt_var_ratio_direct_population"], rtol=2e-10, atol=1e-12)


def analyze(identifier, phenotype, expected_n, discovery, input_dir, output):
    started = time.monotonic()
    source = input_dir / (identifier + "_gws_merged_sumstats.tsv")
    original_hash = sha(source)
    data = pd.read_csv(source, sep="\t", float_precision="round_trip")
    assert len(data) == expected_n and data.SNP.nunique() == expected_n
    required = ["direct_Beta", "BETA", "direct_SE", "SE"]
    assert np.isfinite(data[required].to_numpy(float)).all()
    assert (data[["direct_SE", "SE"]] > 0).all().all()
    # Stored merged effects have already been allele harmonized and scaled.
    # The r_direct_population column belongs to internal FGWAS population_Beta;
    # it is not a covariance with the independent external BOLT BETA estimate.
    effects = data[["direct_Beta", "BETA"]].to_numpy(float)
    sampling = np.zeros((len(data), 2, 2))
    sampling[:, 0, 0] = data.direct_SE.to_numpy() ** 2
    sampling[:, 1, 1] = data.SE.to_numpy() ** 2
    fit = fit_gws_jackknife(effects, sampling, fit_mean=True, max_iter=300, tol=1e-7)
    check_identities(zip(fit["names"], fit["values"]))
    for values in fit["delete_values"]:
        check_identities(zip(fit["names"], values))
    valid = np.isfinite(fit["delete_values"]).all(axis=0) & np.isfinite(fit["values"])
    delta = fit["delete_values"][:, valid] - fit["delete_values"][:, valid].mean(axis=0)
    expected_cov = (len(data) - 1) / len(data) * delta.T @ delta
    np.testing.assert_allclose(fit["sampling_covariance"][np.ix_(valid, valid)], expected_cov, rtol=1e-12, atol=1e-18)
    assert (np.linalg.eigvalsh(fit["delete_covariance"])[:, 0] >= -1e-12).all()
    assert sha(source) == original_hash
    # Preserve the original DGE testing family, independently of moment fitting.
    pvals = 2 * norm.sf(np.abs(data.direct_Beta.to_numpy() / data.direct_SE.to_numpy()))
    order = np.argsort(pvals)
    sorted_q = np.minimum.accumulate((pvals[order] * len(pvals) / np.arange(1, len(pvals) + 1))[::-1])[::-1]
    significant = int(np.sum(np.minimum(sorted_q, 1.) < .05))
    export = output / "export"
    run = output / "fits" / identifier
    run.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(run / "full_refit_jackknife.npz", names=np.asarray(fit["names"]),
                        covariance=fit["covariance"], mean=fit["mean"],
                        delete_values=fit["delete_values"], delete_covariance=fit["delete_covariance"],
                        delete_mean=fit["delete_mean"])
    write_json(run / "full_diagnostics.json", fit["diagnostics"])
    table = pd.DataFrame(dict(analysis_id=identifier, phenotype=phenotype, metric=fit["names"],
                              estimate=fit["values"], se=fit["se"],
                              n_lead_snps=len(data),
                              n_jackknife_deletions=len(data), full_dp_singular=fit["full_dp_singular"]))
    table.to_csv(export / (identifier + "_results.tsv"), sep="\t", index=False, na_rep="NA")
    pd.DataFrame(fit["sampling_covariance"], index=fit["names"], columns=fit["names"]).to_csv(
        export / (identifier + "_metric_sampling_covariance.tsv"), sep="\t", na_rep="NA")
    pd.DataFrame(fit["covariance"], index=["direct", "external_population"], columns=["direct", "external_population"]).to_csv(
        export / (identifier + "_fitted_covariance.tsv"), sep="\t")
    detail = {k: v for k, v in fit["diagnostics"].items()
              if k not in ["block_labels", "block_sizes", "jackknife_iterations", "jackknife_boundary", "objective_trace"]}
    detail.update(analysis_id=identifier, phenotype=phenotype, input_file=source.name, input_sha256=original_hash,
                  discovery=discovery, sampling_cross_covariance=0.,
                  sampling_cross_covariance_reason="Approximately independent DGE and BOLT samples under the existing GWS design; internal FGWAS r_direct_population is not used",
                  source_effects_preserved=True, additional_maf_filter=False, ld_redundancy_weights="equal across selected lead SNPs",
                  n_dge_fdr_lt_0_05=significant, proportion_dge_fdr_lt_0_05=significant / len(data),
                  fit_mean=fit["mean"], observed_arithmetic_mean=effects.mean(axis=0),
                  numerical_identities_verified=True,
                  jackknife_covariance_independently_reconstructed=True, input_unchanged=True,
                  elapsed_seconds=time.monotonic() - started)
    write_json(export / (identifier + "_diagnostics.json"), detail)
    return data, table, detail


def make_figures(frames, tables, details, output):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42, "svg.fonttype": "none"})
    figure_dir = output / "export/figures"
    figure_dir.mkdir(exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(9, 9))
    fig.subplots_adjust(left=.10, right=.975, top=.92, bottom=.13, wspace=.26, hspace=.28)
    for letter, identifier, axis in zip("ABCD", FIGURE_ORDER, axes.flat):
        d = frames[identifier]
        result = tables[identifier].set_index("metric")
        x, y = d.BETA.to_numpy(), d.direct_Beta.to_numpy()
        lo = min(np.quantile(x, .01), np.quantile(y, .01))
        hi = max(np.quantile(x, .99), np.quantile(y, .99))
        pad = .05 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        if len(d) > 100:
            axis.hexbin(x, y, gridsize=42, extent=(lo, hi, lo, hi), bins="log", mincnt=1,
                        cmap="Purples", linewidths=0, rasterized=True)
        else:
            axis.scatter(x, y, s=15, c="#6A51A3", alpha=.8, edgecolors="white", linewidths=.3, rasterized=True)
        axis.axhline(0, color="#DDDDDD", lw=.6)
        axis.axvline(0, color="#DDDDDD", lw=.6)
        axis.plot([lo, hi], [lo, hi], color="#444444", lw=.8, ls="--")
        slope = result.loc["slope_direct_on_population", "estimate"]
        intercept = result.loc["intercept_direct_on_population", "estimate"]
        axis.plot([lo, hi], intercept + slope * np.array([lo, hi]), color="#CB181D", lw=1.3)
        flag = " †" if details[identifier]["full_dp_singular"] else ""
        axis.set_title(f"{letter}  {details[identifier]['phenotype']}{flag}  (n={len(d):,})", fontsize=10, loc="left")
        labels = []
        for name, label in [("slope_direct_on_population", "DGE-on-pop. slope"),
                            ("r_direct_population", "Correlation"),
                            ("sqrt_var_ratio_population_direct", "Pop./DGE SD ratio")]:
            row = result.loc[name]
            labels.append(f"{label}: {row.estimate:.3f} ({row.se:.3f})")
        axis.text(.98, .025, "\n".join(labels), transform=axis.transAxes, ha="right", va="bottom",
                  fontsize=7.4, linespacing=1.4, bbox=dict(facecolor="white", edgecolor="none", alpha=.9, pad=2))
        axis.set(xlim=(lo, hi), ylim=(lo, hi), xlabel="External population effect", ylabel="Direct genetic effect")
        axis.set_aspect("equal", adjustable="box")
        axis.tick_params(labelsize=7)
        axis.spines[["top", "right"]].set_visible(False)
    fig.legend([Line2D([], [], color="#CB181D", lw=1.3), Line2D([], [], color="#444444", lw=.8, ls="--")],
               ["Coherent DGE-on-population fit (free intercept)", "Equal effects"],
               loc="upper center", ncol=2, frameon=False, fontsize=8, bbox_to_anchor=(.5, .985))
    fig.text(.10, .032, "Estimates (SEs) use one fitted centered covariance; SEs refit the mean, weights and PSD constraint after each lead-SNP deletion.\n"
             "† Singular full-fit DGE/external-population covariance; boundary SEs are descriptive. SD ratio = √[Var(pop.)/Var(DGE)].\n"
             "All lead SNPs enter the fits; displayed ranges use padded 1st–99th percentiles. Density shading indicates log counts.\n"
             "EA uses independent 23andMe discovery; discovery overlap for the other traits is not corrected by coherent fitting.",
             fontsize=6.5, linespacing=1.6, color="#444444")
    for suffix in ["pdf", "png"]:
        fig.savefig(figure_dir / ("gws_coherent_comparison." + suffix), dpi=240, bbox_inches="tight")
    plt.close(fig)


def make_workbook(tables, details, output):
    rows, means = [], []
    metric_labels = [("var_direct", "DGE variance"), ("var_population", "Population variance"),
                     ("cov_direct_population", "DGE–population covariance"),
                     ("slope_direct_on_population", "DGE-on-population slope"),
                     ("slope_population_on_direct", "Population-on-DGE slope"),
                     ("r_direct_population", "DGE–population correlation"),
                     ("var_ratio_population_direct", "Population/DGE variance ratio"),
                     ("var_ratio_direct_population", "DGE/population variance ratio"),
                     ("sqrt_var_ratio_population_direct", "Population/DGE SD ratio"),
                     ("sqrt_var_ratio_direct_population", "DGE/population SD ratio")]
    for identifier, phenotype, count, discovery in ANALYSES:
        table = tables[identifier].set_index("metric")
        row = {"Phenotype": phenotype, "No. lead SNPs": count,
               "No. DGE FDR < 0.05": details[identifier]["n_dge_fdr_lt_0_05"],
               "Proportion DGE FDR < 0.05": details[identifier]["proportion_dge_fdr_lt_0_05"]}
        for metric, label in metric_labels:
            row[label] = table.loc[metric, "estimate"]
            row[label + " SE"] = table.loc[metric, "se"]
        row["Singular full-fit DGE/population covariance?"] = "Yes" if details[identifier]["full_dp_singular"] else "No"
        rows.append(row)
        for metric in ["mean_direct", "mean_population", "intercept_direct_on_population", "intercept_population_on_direct"]:
            means.append(dict(phenotype=phenotype, metric=metric, estimate=table.loc[metric, "estimate"], se=table.loc[metric, "se"]))
    summary = pd.DataFrame(rows)
    summary.to_csv(output / "export/gws_coherent_summary.tsv", sep="\t", index=False, na_rep="NA")
    all_results = pd.concat(tables.values(), ignore_index=True)
    all_results.to_csv(output / "export/gws_coherent_all_results.tsv", sep="\t", index=False, na_rep="NA")
    notes = pd.DataFrame([
        ("Inputs", "Existing harmonized and scaled four GWS lead sets are retained. DGE=direct_Beta; external population=BETA, not population_Beta."),
        ("Sampling covariance", "Cross-sample covariance is set to zero under the original approximately independent DGE/BOLT design. Internal FGWAS r_direct_population does not describe this pair."),
        ("Primary estimator", "Joint Gaussian working-model fit of a free effect mean and PSD centered covariance, using the coherent covariance Fisher/GLS solver. Equal scalar weights for the selected approximately independent leads; precision weighting remains joint and SNP-specific."),
        ("Point estimates", "Full-sample fits; not bootstrap means. Both slopes, both variance ratios, both SD ratios and the correlation derive from one covariance matrix."),
        ("SEs", "Full leave-one-lead-SNP jackknife; reprofile means and refit all covariance weights and constraints per deletion. No undefined deletion is dropped. Joint 14-statistic sampling covariances are in accompanying TSV files."),
        ("SD versus RMS", "Primary covariance is centered around fitted means, so sqrt variance ratios are SD ratios. They are not uncentered RMS ratios unless means are zero."),
        ("Finite-sample target", "Profile Gaussian ML is not REML or finite-sample unbiased. Heterogeneous precision gives a model-dependent covariance target, distinct from the arithmetic raw diagnostic."),
        ("Flag", "Yes only for singular full-fit DGE/external-population 2×2 covariance after diagonal standardization, lambda_min <=1e−8 max(lambda_max,1e−12). Deletion singularities do not set the flag; boundary SEs do not establish precision at |r|=1."),
        ("Selection", "EA discovery uses independent 23andMe data; discovery overlap for height/BMI/neuroticism may induce winner's curse/conditional biases. PSD fitting and resampling a fixed lead set do not correct discovery selection."),
        ("DGE FDR", "Original two-sided DGE z tests, BH separately within each phenotype, threshold 0.05; all retained leads form the denominator. These per-SNP tests do not depend on the covariance estimator."),
        ("Original analysis", "Exact original scaling factors and upstream FGWAS filenames have not been recovered. Reproduction currently starts from the existing harmonized, scaled lead-SNP inputs, supplied externally."),
    ], columns=["Item", "Definition"])
    path = output / "export/GWS_coherent_covariance_results.xlsx"
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        summary.to_excel(writer, sheet_name="GWS comparison", index=False, na_rep="NA")
        all_results.to_excel(writer, sheet_name="Fitted statistics", index=False, na_rep="NA")
        pd.DataFrame(means).to_excel(writer, sheet_name="Means and intercepts", index=False, na_rep="NA")
        notes.to_excel(writer, sheet_name="Notes", index=False)
        for sheet in writer.book:
            sheet.sheet_view.showGridLines = False
            sheet.freeze_panes = "B2"
            sheet.auto_filter.ref = sheet.dimensions
            for row in sheet:
                for cell in row:
                    cell.font = Font(name="Times New Roman", size=9, bold=cell.row == 1)
                    cell.alignment = Alignment(vertical="center", wrap_text=cell.row == 1 or sheet.title == "Notes")
                    if cell.row == 1:
                        cell.fill = PatternFill("solid", fgColor="E8EDF2")
                    elif cell.row % 2:
                        cell.fill = PatternFill("solid", fgColor="F5F7FA")
                    if cell.row > 1 and isinstance(cell.value, float):
                        cell.number_format = "0.000000E+00" if (0 < abs(cell.value) < .001) else "0.000"
            for column in sheet.columns:
                sheet.column_dimensions[column[0].column_letter].width = 19 if sheet.title == "GWS comparison" else 27
            sheet.column_dimensions["A"].width = 27
            sheet.row_dimensions[1].height = 62
            if sheet.title == "Notes":
                sheet.column_dimensions["B"].width = 105
                for index in range(2, sheet.max_row + 1):
                    sheet.row_dimensions[index].height = 50
    return path, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    (output / "export").mkdir(parents=True, exist_ok=True)
    frames, tables, details = {}, {}, {}
    for identifier, phenotype, count, discovery in ANALYSES:
        print("Starting", identifier, count, "lead SNPs", flush=True)
        frames[identifier], tables[identifier], details[identifier] = analyze(identifier, phenotype, count, discovery, args.input_dir, output)
        write_json(output / "status.json", dict(completed=list(details), current=identifier, all_complete=False))
        print("Finished", identifier, "in", round(details[identifier]["elapsed_seconds"], 2), "seconds", flush=True)
    workbook, summary = make_workbook(tables, details, output)
    make_figures(frames, tables, details, output)
    manifest = dict(complete=True, created_utc=datetime.now(timezone.utc).isoformat(),
                    analyses=list(details), n_analyses=4, total_lead_snps=6523, refitted_jackknife_deletions=6523,
                    centered_covariance_primary=True, covariance_basis=["direct", "external_population"],
                    no_average_ntc_inferred=True, no_snp_level_inputs_in_export=True,
                    fit_diagnostics=details, workbook_sha256=sha(workbook),
                    code_sha256={Path(__file__).name: sha(__file__), "coherent_estimator.py": sha(Path(__file__).with_name("coherent_estimator.py"))})
    write_json(output / "export/manifest.json", manifest)
    write_json(output / "status.json", dict(completed=list(details), all_complete=True))
    print(summary[["Phenotype", "DGE–population correlation", "DGE-on-population slope", "Population/DGE SD ratio",
                   "Singular full-fit DGE/population covariance?"]].to_string(index=False), flush=True)
    print("All four analyses complete. Export directory:", output / "export", flush=True)


if __name__ == "__main__":
    main()
