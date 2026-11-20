#!/usr/bin/env python3
"""Compile and plot the v2 EA and height S-LDSC enrichment results."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
CACHE_DIR = ROOT / "processed" / ".cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(CACHE_DIR / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(CACHE_DIR))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch, Rectangle


PHENOTYPE_LABELS = {"ea": "Educational attainment", "height": "Height"}
EFFECT_LABELS = {"direct": "Direct", "population": "Population"}
COLORS = {"Direct": "#D95F59", "Population": "#159A9C"}
CAHOY = ((2, "Oligodendrocytes"), (3, "Neurons"), (1, "Astrocytes"))
BASELINE = (
    ("Coding_UCSCL2_0", "Coding"),
    ("Conserved_LindbladTohL2_0", "Conserved (Lindblad-Toh)"),
    ("CTCF_HoffmanL2_0", "CTCF"),
    ("DGF_ENCODEL2_0", "DGF"),
    ("DHS_TrynkaL2_0", "DHS"),
    ("Enhancer_AnderssonL2_0", "Enhancer (Andersson)"),
    ("Enhancer_HoffmanL2_0", "Enhancer (Hoffman)"),
    ("FetalDHS_TrynkaL2_0", "Fetal DHS"),
    ("H3K27ac_HniszL2_0", "H3K27ac (Hnisz)"),
    ("H3K27ac_PGC2L2_0", "H3K27ac (PGC2)"),
    ("H3K4me1_TrynkaL2_0", "H3K4me1"),
    ("H3K4me3_TrynkaL2_0", "H3K4me3"),
    ("H3K9ac_TrynkaL2_0", "H3K9ac"),
    ("Intron_UCSCL2_0", "Intron"),
    ("PromoterFlanking_HoffmanL2_0", "Promoter flanking"),
    ("Promoter_UCSCL2_0", "Promoter"),
    ("Repressed_HoffmanL2_0", "Repressed"),
    ("SuperEnhancer_HniszL2_0", "Super enhancer (Hnisz)"),
    ("TFBS_ENCODEL2_0", "Transcription factor binding site"),
    ("Transcr_HoffmanL2_0", "Transcribed"),
    ("TSS_HoffmanL2_0", "Transcription start site"),
    ("UTR_3_UCSCL2_0", "3' UTR"),
    ("UTR_5_UCSCL2_0", "5' UTR"),
    ("WeakEnhancer_HoffmanL2_0", "Weak enhancer"),
    ("GERP.NSL2_0", "Conserved (GERP NS)"),
)


def project_root() -> Path:
    return Path(__file__).resolve().parents[3]


def parse_args() -> argparse.Namespace:
    root = project_root()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=root / "processed" / "ldsc" / "stratified_ldsc_v2",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=root / "processed" / "ldsc" / "stratified_ldsc_v2" / "figures",
    )
    parser.add_argument(
        "--phenotypes",
        nargs="+",
        choices=tuple(PHENOTYPE_LABELS),
        default=list(PHENOTYPE_LABELS),
    )
    return parser.parse_args()


def read_results(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(path)
    data = pd.read_csv(path, sep="\t")
    required = {"Category", "Enrichment", "Enrichment_std_error"}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"{path} lacks columns: {sorted(missing)}")
    return data


def select_one(data: pd.DataFrame, category: str, path: Path) -> pd.Series:
    selected = data.loc[data["Category"] == category]
    if len(selected) != 1:
        raise ValueError(f"Expected one {category!r} row in {path}, found {len(selected)}")
    return selected.iloc[0]


def compile_phenotype(input_dir: Path, phenotype: str) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for effect, effect_label in EFFECT_LABELS.items():
        baseline_path = input_dir / phenotype / f"{effect}.baselineLD.results"
        baseline = read_results(baseline_path)
        for order, (category, label) in enumerate(BASELINE):
            result = select_one(baseline, category, baseline_path)
            rows.append(
                {
                    "phenotype": phenotype,
                    "phenotype_label": PHENOTYPE_LABELS[phenotype],
                    "section": "Baseline annotations",
                    "annotation": label,
                    "source_category": category,
                    "order": order,
                    "effect": effect_label,
                    "enrichment": result["Enrichment"],
                    "enrichment_se": result["Enrichment_std_error"],
                    "source_file": str(baseline_path),
                }
            )

        for order, (cahoy_id, label) in enumerate(CAHOY):
            cahoy_path = input_dir / phenotype / f"{effect}.cahoy.{cahoy_id}.control.results"
            cahoy = read_results(cahoy_path)
            result = select_one(cahoy, "L2_0", cahoy_path)
            rows.append(
                {
                    "phenotype": phenotype,
                    "phenotype_label": PHENOTYPE_LABELS[phenotype],
                    "section": "Cahoy et al. (2008) annotations",
                    "annotation": label,
                    "source_category": "L2_0",
                    "order": order,
                    "effect": effect_label,
                    "enrichment": result["Enrichment"],
                    "enrichment_se": result["Enrichment_std_error"],
                    "source_file": str(cahoy_path),
                }
            )

    compiled = pd.DataFrame(rows)
    compiled["ci_low"] = compiled["enrichment"] - 1.96 * compiled["enrichment_se"]
    compiled["ci_high"] = compiled["enrichment"] + 1.96 * compiled["enrichment_se"]
    return compiled


def section_strip(fig: plt.Figure, ax: plt.Axes, title: str) -> None:
    bounds = ax.get_position()
    strip_gap = 0.006
    strip_height = 0.024
    fig.add_artist(
        Rectangle(
            (bounds.x0, bounds.y1 + strip_gap),
            bounds.width,
            strip_height,
            transform=fig.transFigure,
            clip_on=False,
            facecolor="#F2F2F2",
            edgecolor="#333333",
            linewidth=0.8,
        )
    )
    fig.text(
        bounds.x0 + bounds.width / 2,
        bounds.y1 + strip_gap + strip_height / 2,
        title,
        transform=fig.transFigure,
        ha="center",
        va="center",
        fontsize=11,
        color="#222222",
    )


def draw_section(ax: plt.Axes, data: pd.DataFrame, annotations: list[str]) -> None:
    y = np.arange(len(annotations))
    offsets = {"Direct": -0.19, "Population": 0.19}
    bar_height = 0.34
    for effect in ("Direct", "Population"):
        effect_data = (
            data.loc[data["effect"] == effect]
            .set_index("annotation")
            .loc[annotations]
            .reset_index()
        )
        values = effect_data["enrichment"].to_numpy(dtype=float)
        errors = effect_data["enrichment_se"].to_numpy(dtype=float) * 1.96
        positions = y + offsets[effect]
        ax.barh(
            positions,
            values,
            height=bar_height,
            color=COLORS[effect],
            edgecolor="none",
            alpha=0.92,
            zorder=2,
        )
        ax.errorbar(
            values,
            positions,
            xerr=errors,
            fmt="none",
            ecolor="#252525",
            elinewidth=0.85,
            capsize=2.4,
            capthick=0.85,
            zorder=3,
        )

    ax.set_yticks(y)
    ax.set_yticklabels(annotations, fontsize=9.2)
    ax.set_ylim(len(annotations) - 0.45, -0.55)
    ax.axvline(0, color="#C8C8C8", linewidth=0.75, zorder=0)
    ax.axvline(1, color="#252525", linewidth=0.85, linestyle=(0, (4, 3)), zorder=1)
    ax.grid(axis="x", color="#E6E6E6", linewidth=0.7, zorder=0)
    ax.tick_params(axis="x", labelsize=9)
    ax.tick_params(axis="y", length=0)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#555555")
    ax.set_axisbelow(True)


def plot_phenotype(data: pd.DataFrame, phenotype: str, output_dir: Path) -> None:
    cahoy_data = data.loc[data["section"].str.startswith("Cahoy")]
    baseline_data = data.loc[data["section"] == "Baseline annotations"]
    cahoy_labels = [label for _, label in CAHOY]
    baseline_labels = [label for _, label in BASELINE]

    all_limits = data[["ci_low", "ci_high"]].to_numpy(dtype=float)
    x_min = np.nanmin(all_limits)
    x_max = np.nanmax(all_limits)
    span = max(x_max - x_min, 1.0)
    x_limits = (min(0.0, x_min) - 0.035 * span, x_max + 0.035 * span)

    fig = plt.figure(figsize=(10.2, 9.1), facecolor="white")
    grid = fig.add_gridspec(
        2,
        1,
        height_ratios=(3.25, len(BASELINE)),
        hspace=0.12,
        left=0.32,
        right=0.985,
        top=0.935,
        bottom=0.07,
    )
    ax_cahoy = fig.add_subplot(grid[0])
    ax_baseline = fig.add_subplot(grid[1], sharex=ax_cahoy)

    draw_section(ax_cahoy, cahoy_data, cahoy_labels)
    draw_section(ax_baseline, baseline_data, baseline_labels)
    ax_cahoy.set_xlim(*x_limits)
    ax_cahoy.tick_params(axis="x", labelbottom=False)
    ax_baseline.set_xlabel("Enrichment", fontsize=10.5)
    section_strip(fig, ax_cahoy, "Cahoy et al. (2008) annotations")
    section_strip(fig, ax_baseline, "BaselineLD v2.2 annotations")

    handles = [Patch(facecolor=COLORS[label], label=label) for label in ("Direct", "Population")]
    fig.legend(
        handles=handles,
        loc="upper right",
        bbox_to_anchor=(0.98, 0.995),
        ncol=2,
        frameon=False,
        fontsize=9.5,
        handlelength=1.2,
        columnspacing=1.4,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    stem = "sLDSC_EA_v2" if phenotype == "ea" else "sLDSC_height_v2"
    png_path = output_dir / f"{stem}.png"
    pdf_path = output_dir / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, facecolor="white")
    fig.savefig(pdf_path, facecolor="white")
    plt.close(fig)
    print(f"Wrote {png_path}")
    print(f"Wrote {pdf_path}")


def main() -> None:
    args = parse_args()
    args.input_dir = args.input_dir.resolve()
    args.output_dir = args.output_dir.resolve()
    for phenotype in args.phenotypes:
        compiled = compile_phenotype(args.input_dir, phenotype)
        args.output_dir.mkdir(parents=True, exist_ok=True)
        csv_path = args.output_dir / f"sLDSC_{phenotype}_v2_plot_data.csv"
        compiled.to_csv(csv_path, index=False)
        print(f"Wrote {csv_path}")
        plot_phenotype(compiled, phenotype, args.output_dir)


if __name__ == "__main__":
    main()
