#!/usr/bin/env python3
"""Extract cohort-level statistics for v2 Supplementary Table 2.

The v2 meta-analysis JSON manifests are the source of truth for included
summary-statistic files. Effective sample sizes are calculated among HapMap3
SNPs, matching the method used for the original supplementary table.
"""

from __future__ import annotations

# Resolve external paths from the shared WF_* configuration.
import sys as _wf_sys
from pathlib import Path as _WfPath
_wf_sys.path.insert(0, str(_WfPath(__file__).resolve().parents[2]))
from config.paths import project_path, load_manifest


import argparse
import csv
import gzip
import json
import math
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, Iterable, Optional, Tuple

import numpy as np
import pandas as pd


# Matches the v2 production runner's --binary phenotype list.
BINARY_PHENOTYPES = {
    "adhd", "asthma", "aud", "cannabis", "copd", "depression", "eczema",
    "eversmoker", "hayfever", "hypertension", "migraine", "nearsight", "rhinitis",
}
BINARY_N_METHOD = "v2_binary_from_se"

RG_RE = re.compile(
    r"^Genetic Correlation:\s*([^\s(]+)\s*\(([^)]+)\)", re.MULTILINE
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest-dir", type=Path, required=True)
    parser.add_argument("--hm3", type=Path, required=True)
    parser.add_argument(
        "--ld-score-dir",
        type=Path,
        default=Path(project_path('${WF_REFERENCE_ROOT}/ld_ref_panel/eur_w_ld_chr')),
        help="LDSC files used to map chromosome-position identifiers to HapMap3 rsIDs.",
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--inventory-only",
        action="store_true",
        help="Inspect source and companion files without reading all SNP rows.",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Retain completed rows already present in the output TSV.",
    )
    parser.add_argument("--workers", type=int, default=1)
    return parser.parse_args()


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def load_hm3(path: Path) -> set[str]:
    with path.open() as handle:
        header = handle.readline().split()
        snp_index = header.index("SNP") if "SNP" in header else 0
        return {
            fields[snp_index]
            for line in handle
            if (fields := line.split()) and len(fields) > snp_index
        }


def load_hm3_positions(ld_score_dir: Path, hm3: set[str]) -> set[str]:
    positions = set()
    for chromosome in range(1, 23):
        path = ld_score_dir / f"{chromosome}.l2.ldscore.gz"
        frame = pd.read_csv(path, sep="\t", usecols=["CHR", "SNP", "BP"])
        frame = frame.loc[frame["SNP"].isin(hm3)]
        positions.update(
            frame["CHR"].astype(str) + ":" + frame["BP"].astype(str)
        )
    return positions


def source_header(path: Path) -> list[str]:
    with open_text(path) as handle:
        line = handle.readline().strip()
    return line.split(",") if line.count(",") > max(line.count("\t"), line.count(" ")) else line.split()


def source_sep(path: Path) -> str:
    with open_text(path) as handle:
        line = handle.readline()
    return "," if line.count(",") > max(line.count("\t"), line.count(" ")) else r"\s+"


def safe_divide(numerator, denominator):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(denominator > 0, numerator / denominator, np.nan)


def derive_population_n(chunk: pd.DataFrame) -> np.ndarray:
    numeric = [column for column in chunk if column not in {"SNP", "A1", "A2"}]
    for column in numeric:
        chunk[column] = pd.to_numeric(chunk[column], errors="coerce")
    var_paternal = np.square(chunk["se_paternal"])
    var_maternal = np.square(chunk["se_maternal"])
    cov_parental = (
        chunk["rg_paternal_maternal"]
        * chunk["se_paternal"]
        * chunk["se_maternal"]
    )
    var_average_parental = 0.25 * (
        var_paternal + var_maternal + 2.0 * cov_parental
    )
    cov_direct_average_parental = 0.5 * (
        chunk["rg_direct_paternal"]
        * chunk["se_direct"]
        * chunk["se_paternal"]
        + chunk["rg_direct_maternal"]
        * chunk["se_direct"]
        * chunk["se_maternal"]
    )
    var_population = (
        np.square(chunk["se_direct"])
        + var_average_parental
        + 2.0 * cov_direct_average_parental
    )
    var_population = np.where(var_population >= 0, var_population, np.nan)
    return safe_divide(
        1.0,
        2.0 * chunk["f"] * (1.0 - chunk["f"]) * var_population,
    )


def effective_n_medians(
    path: Path, hm3: set[str], hm3_positions: set[str],
    binary: bool = False, phvar: float = 1.0,
) -> Tuple[float, float, int, int]:
    header = set(source_header(path))
    has_population_n = "n_population" in header
    if binary:
        if not math.isfinite(phvar) or phvar <= 0:
            raise ValueError("Manifest phvar must be finite and positive")
        usecols = ["SNP", "f", "se_direct"]
        if "se_population" in header:
            usecols.append("se_population")
        else:
            usecols += ["se_paternal", "se_maternal", "rg_direct_paternal",
                        "rg_direct_maternal", "rg_paternal_maternal"]
        missing = set(usecols) - header
        if missing:
            raise ValueError("Missing binary effective-N columns: " + ", ".join(sorted(missing)))
    elif has_population_n:
        usecols = ["SNP", "n_direct", "n_population"]
    else:
        usecols = [
            "SNP",
            "f",
            "n_direct",
            "se_direct",
            "se_paternal",
            "se_maternal",
            "rg_direct_paternal",
            "rg_direct_maternal",
            "rg_paternal_maternal",
        ]
        missing = set(usecols) - header
        if missing:
            raise ValueError(
                "Missing columns needed to derive population effective N: "
                + ", ".join(sorted(missing))
            )
    direct_parts = []
    population_parts = []
    n_hm3 = 0
    n_source_rows = 0
    for chunk in pd.read_csv(
        path,
        sep=source_sep(path),
        usecols=usecols,
        chunksize=250_000,
        dtype={"SNP": str},
    ):
        n_source_rows += len(chunk)
        chunk = chunk.loc[
            chunk["SNP"].isin(hm3) | chunk["SNP"].isin(hm3_positions)
        ]
        if chunk.empty:
            continue
        n_hm3 += len(chunk)
        if binary:
            # Match v2: round 4 / [2 f(1-f) SE^2] per SNP, then take
            # the HM3 median. Manifest phvar scales SE^2 (default 1).
            chunk = chunk.copy()
            for column in usecols:
                if column != "SNP":
                    chunk[column] = pd.to_numeric(chunk[column], errors="coerce")
            valid_f = np.isfinite(chunk["f"]) & (chunk["f"] > 0) & (chunk["f"] < 1)
            chunk.loc[~valid_f, "f"] = np.nan
            for column in [c for c in usecols if c.startswith("se_")]:
                chunk.loc[~np.isfinite(chunk[column]) | (chunk[column] <= 0), column] = np.nan
            genotype_variance = 2 * chunk["f"] * (1 - chunk["f"])
            direct_parts.append(np.round(safe_divide(
                4 * phvar, genotype_variance * chunk["se_direct"] ** 2)))
            if "se_population" in header:
                population = safe_divide(4 * phvar, genotype_variance * chunk["se_population"] ** 2)
            else:
                population = 4 * phvar * derive_population_n(chunk)
            population_parts.append(np.round(population))
            continue
        direct_parts.append(pd.to_numeric(chunk["n_direct"], errors="coerce").to_numpy())
        if has_population_n:
            population_parts.append(
                pd.to_numeric(chunk["n_population"], errors="coerce").to_numpy()
            )
        else:
            population_parts.append(derive_population_n(chunk))
    if not direct_parts:
        return math.nan, math.nan, 0, n_source_rows
    direct = np.concatenate(direct_parts)
    population = np.concatenate(population_parts)
    return (
        float(np.nanmedian(direct)),
        float(np.nanmedian(population)),
        n_hm3,
        n_source_rows,
    )


def parse_clean_report(path: Path) -> Tuple[Optional[int], Optional[int]]:
    if not path.exists():
        return None, None
    frame = pd.read_csv(path, sep=r"\s+")
    if frame.empty or not {"numSNPsIn", "numSNPsOut"}.issubset(frame.columns):
        return None, None
    return int(frame.iloc[0]["numSNPsIn"]), int(frame.iloc[0]["numSNPsOut"])


def parse_reference_rg(path: Path) -> Tuple[Optional[float], Optional[float]]:
    if not path.exists():
        return None, None
    match = RG_RE.search(path.read_text(errors="replace"))
    if not match:
        return None, None
    try:
        return float(match.group(1)), float(match.group(2))
    except ValueError:
        return None, None


def manifest_entries(manifest_dir: Path) -> Iterable[Dict[str, str]]:
    for manifest in sorted(manifest_dir.glob("*_inputfiles_v2.json")):
        phenotype = manifest.name.removesuffix("_inputfiles_v2.json")
        payload = load_manifest(manifest)
        for input_key, config in payload.items():
            yield {
                "phenotype": phenotype,
                "input_key": str(input_key),
                "source_file": str(config["path2file"]),
                "manifest_file": str(manifest),
                "meta_phvar": float(config.get("phvar", 1.0)),
            }


def companion_paths(source: Path) -> Tuple[Path, Path]:
    return source.parent / "clean.rep", source.parent / "refldsc.log"


FIELDS = [
    "phenotype",
    "input_key",
    "source_file",
    "manifest_file",
    "meta_phvar",
    "effective_n_method",
    "source_exists",
    "source_header",
    "median_effective_n_direct_hm3",
    "median_effective_n_population_hm3",
    "n_hm3_rows",
    "n_source_rows",
    "n_snps_pre_qc",
    "n_snps_post_qc",
    "clean_report_file",
    "reference_rg",
    "reference_rg_se",
    "reference_rg_log",
    "status",
    "error",
]


def completed_rows(path: Path) -> Dict[Tuple[str, str, str], Dict[str, str]]:
    if not path.exists():
        return {}
    with path.open() as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        completed = {}
        for row in rows:
            if row.get("status") != "ok":
                continue
            if (row["phenotype"] in BINARY_PHENOTYPES
                    and row.get("effective_n_method") != BINARY_N_METHOD):
                continue
            if row["input_key"] == "R10" and not row.get("n_source_rows"):
                continue
            try:
                complete_effective_n = (
                    int(float(row.get("n_hm3_rows", 0))) > 0
                    and math.isfinite(float(row["median_effective_n_direct_hm3"]))
                    and math.isfinite(float(row["median_effective_n_population_hm3"]))
                )
            except (KeyError, TypeError, ValueError):
                complete_effective_n = False
            if not complete_effective_n:
                continue
            completed[(row["phenotype"], row["input_key"], row["source_file"])] = {field: row.get(field, "") for field in FIELDS}
        return completed


def extract_entry(
    entry: Dict[str, str],
    hm3: set[str],
    hm3_positions: set[str],
    inventory_only: bool,
):
    source = Path(entry["source_file"])
    clean_report, rg_log = companion_paths(source)
    row: Dict[str, object] = {
        **entry,
        "source_exists": source.exists(),
        "source_header": "",
        "effective_n_method": (BINARY_N_METHOD if entry["phenotype"] in BINARY_PHENOTYPES
                               else "source_n_columns_or_population_covariance"),
        "median_effective_n_direct_hm3": "",
        "median_effective_n_population_hm3": "",
        "n_hm3_rows": "",
        "n_source_rows": "",
        "n_snps_pre_qc": "",
        "n_snps_post_qc": "",
        "clean_report_file": str(clean_report),
        "reference_rg": "",
        "reference_rg_se": "",
        "reference_rg_log": str(rg_log),
        "status": "ok",
        "error": "",
    }
    try:
        if not source.exists():
            raise FileNotFoundError(source)
        row["source_header"] = ",".join(source_header(source))
        pre_qc, post_qc = parse_clean_report(clean_report)
        row["n_snps_pre_qc"] = "" if pre_qc is None else pre_qc
        row["n_snps_post_qc"] = "" if post_qc is None else post_qc
        rg, rg_se = parse_reference_rg(rg_log)
        row["reference_rg"] = "" if rg is None else rg
        row["reference_rg_se"] = "" if rg_se is None else rg_se
        if not inventory_only:
            direct, population, n_hm3, n_source_rows = effective_n_medians(
                source, hm3, hm3_positions,
                binary=entry["phenotype"] in BINARY_PHENOTYPES,
                phvar=float(entry.get("meta_phvar", 1.0)),
            )
            row["median_effective_n_direct_hm3"] = direct
            row["median_effective_n_population_hm3"] = population
            row["n_hm3_rows"] = n_hm3
            row["n_source_rows"] = n_source_rows
    except Exception as exc:  # Keep a complete audit trail across cohorts.
        row["status"] = "error"
        row["error"] = f"{type(exc).__name__}: {exc}"
    return row


def main() -> None:
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    hm3 = set() if args.inventory_only else load_hm3(args.hm3)
    hm3_positions = (
        set() if args.inventory_only else load_hm3_positions(args.ld_score_dir, hm3)
    )
    done = completed_rows(args.output) if args.resume else {}
    entries = [
        entry
        for entry in manifest_entries(args.manifest_dir)
        if (entry["phenotype"], entry["input_key"], entry["source_file"])
        not in done
    ]

    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        for row in done.values():
            writer.writerow(row)
        handle.flush()

        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as executor:
            futures = {
                executor.submit(
                    extract_entry, entry, hm3, hm3_positions, args.inventory_only
                ): entry
                for entry in entries
            }
            for future in as_completed(futures):
                row = future.result()
                writer.writerow(row)
                handle.flush()
                print(
                    f"[{row['status']}] {row['phenotype']} {row['input_key']}",
                    flush=True,
                )


if __name__ == "__main__":
    main()
