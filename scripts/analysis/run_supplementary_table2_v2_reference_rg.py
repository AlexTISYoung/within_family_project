#!/usr/bin/env python3
"""Fill missing cohort/reference genetic correlations for v2 Table 2.

Jobs write to a dedicated work directory and can be resumed. Existing valid
refldsc.log estimates next to cohort QC outputs are retained.
"""

from __future__ import annotations

# Resolve external paths from the shared WF_* configuration.
import sys as _wf_sys
from pathlib import Path as _WfPath
_wf_sys.path.insert(0, str(_WfPath(__file__).resolve().parents[2]))
from config.paths import project_path


import argparse
import csv
import gzip
import math
import os
import re
import subprocess
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.special import erfc


PROJECT_ROOT = Path(project_path('${WF_PROJECT_ROOT}'))
REFERENCE_ROOT = PROJECT_ROOT / "processed" / "reference_samples"
REFERENCES = {
    "aafb": REFERENCE_ROOT / "aafb_ref/aafb_ref.sumstats.gz",
    "adhd": REFERENCE_ROOT / "adhd_ref/adhd_ref.sumstats.gz",
    "agemenarche": REFERENCE_ROOT / "agemenarche_ref/agemenarche_ref.sumstats.gz",
    "asthma": REFERENCE_ROOT / "asthma_ref/asthma_ref.sumstats.gz",
    "aud": REFERENCE_ROOT / "dpw_ref/dpw_ref.sumstats.gz",
    "bmi": REFERENCE_ROOT / "bmi_ref/bmi_ref.sumstats.gz",
    "bpd": REFERENCE_ROOT / "bpd_ref/bpd_ref.sumstats.gz",
    "bps": REFERENCE_ROOT / "bps_ref/bps_ref.sumstats.gz",
    "cannabis": REFERENCE_ROOT / "cannabis_ref/cannabis_ref.sumstats.gz",
    "cognition": REFERENCE_ROOT / "cognition_ref/cognition_ref.sumstats.gz",
    "copd": REFERENCE_ROOT / "fev_ref/fev_ref.sumstats.gz",
    "cpd": REFERENCE_ROOT / "cpd_ref/cpd_ref.sumstats.gz",
    "depression": REFERENCE_ROOT / "depression_ref/depression_ref.sumstats.gz",
    "depsymp": REFERENCE_ROOT / "depsymp_ref/depsymp_ref.sumstats.gz",
    "dpw": REFERENCE_ROOT / "dpw_ref/dpw_ref.sumstats.gz",
    "ea": REFERENCE_ROOT / "ea_ref/ea_ref.sumstats.gz",
    "eczema": REFERENCE_ROOT / "eczema_ref/eczema_ref.sumstats.gz",
    "eversmoker": REFERENCE_ROOT / "eversmoker_ref/eversmoker_ref.sumstats.gz",
    "extraversion": REFERENCE_ROOT / "extraversion_ref/extraversion_ref.sumstats.gz",
    "fev": REFERENCE_ROOT / "fev_ref/fev_ref.sumstats.gz",
    "hayfever": REFERENCE_ROOT / "hayfever_ref/hayfever_ref.sumstats.gz",
    "hdl": REFERENCE_ROOT / "hdl_ref/hdl_ref.sumstats.gz",
    "health": REFERENCE_ROOT / "health_ref/health_ref.sumstats.gz",
    "height": REFERENCE_ROOT / "height_ref/height_ref.sumstats.gz",
    "hhincome": REFERENCE_ROOT / "hhincome_ref/hhincome_ref.sumstats.gz",
    "hypertension": REFERENCE_ROOT / "bps_ref/bps_ref.sumstats.gz",
    "income": REFERENCE_ROOT / "income_ref/income_ref.sumstats.gz",
    "migraine": REFERENCE_ROOT / "migraine_ref/migraine_ref.sumstats.gz",
    "morningperson": REFERENCE_ROOT / "morningperson_ref/morningperson_ref.sumstats.gz",
    "nchildren": REFERENCE_ROOT / "nchildren_ref/nchildren_ref.sumstats.gz",
    "nearsight": REFERENCE_ROOT / "nearsight_ref/nearsight_ref.sumstats.gz",
    "neuroticism": REFERENCE_ROOT / "neuroticism_ref/neuroticism_ref.sumstats.gz",
    "nonhdl": REFERENCE_ROOT / "nonhdl_ref/nonhdl_ref.sumstats.gz",
    "swb": REFERENCE_ROOT / "swb_ref/swb_ref.sumstats.gz",
}

_ldsc_python = os.environ.get("WF_LDSC_PYTHON", sys.executable)
LDSC_PYTHON = Path(shutil.which(_ldsc_python) or _ldsc_python).expanduser().resolve()
LDSC_ROOT = Path(project_path('${WF_TOOLS_ROOT}/ldsc/ldsc'))
MUNGE = LDSC_ROOT / "munge_sumstats.py"
LDSC = LDSC_ROOT / "ldsc.py"
HM3 = Path(project_path('${WF_REFERENCE_ROOT}/PH3_Reference/w_hm3.snplist'))
EUR_LD = Path(project_path('${WF_REFERENCE_ROOT}/ld_ref_panel/eur_w_ld_chr'))
HM3_SNPS: set[str] = set()
HM3_POSITION_TO_SNP: dict[str, str] = {}
RG_RE = re.compile(
    r"^Genetic Correlation:\s*([^\s(]+)\s*\(([^)]+)\)", re.MULTILINE
)

FIELDS = [
    "phenotype",
    "input_key",
    "source_file",
    "reference_file",
    "ld_score_dir",
    "reference_rg",
    "reference_rg_se",
    "result_log",
    "result_source",
    "status",
    "error",
]


class NoHapMap3RowsError(ValueError):
    """The source has no rsID rows that can enter the reference LDSC analysis."""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--resume", action="store_true")
    return parser.parse_args()


def clean_float(value: object) -> Optional[float]:
    if value is None or str(value).strip().lower() in {"", "na", "nan", "none"}:
        return None
    try:
        parsed = float(str(value).strip())
        return parsed if math.isfinite(parsed) else None
    except ValueError:
        return None


def parse_rg(path: Path) -> Tuple[Optional[float], Optional[float]]:
    if not path.exists():
        return None, None
    match = RG_RE.search(path.read_text(errors="replace"))
    if not match:
        return None, None
    try:
        rg, rg_se = float(match.group(1)), float(match.group(2))
        if not math.isfinite(rg) or not math.isfinite(rg_se):
            return None, None
        return rg, rg_se
    except ValueError:
        return None, None


def has_rg_record(path: Path) -> bool:
    return path.exists() and RG_RE.search(path.read_text(errors="replace")) is not None


def open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_header(path: Path) -> list[str]:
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


def load_hm3() -> set[str]:
    with HM3.open() as handle:
        header = handle.readline().split()
        snp_index = header.index("SNP") if "SNP" in header else 0
        return {
            fields[snp_index]
            for line in handle
            if (fields := line.split()) and len(fields) > snp_index
        }


def load_hm3_position_map(hm3: set[str]) -> dict[str, str]:
    position_to_snp = {}
    for chromosome in range(1, 23):
        path = EUR_LD / f"{chromosome}.l2.ldscore.gz"
        frame = pd.read_csv(path, sep="\t", usecols=["CHR", "SNP", "BP"])
        frame = frame.loc[frame["SNP"].isin(hm3)]
        position_to_snp.update(
            zip(
                frame["CHR"].astype(str) + ":" + frame["BP"].astype(str),
                frame["SNP"].astype(str),
            )
        )
    return position_to_snp


def derive_population(chunk: pd.DataFrame) -> pd.DataFrame:
    theta_average_parental = 0.5 * (
        chunk["theta_paternal"] + chunk["theta_maternal"]
    )
    var_average_parental = 0.25 * (
        np.square(chunk["se_paternal"])
        + np.square(chunk["se_maternal"])
        + 2.0
        * chunk["rg_paternal_maternal"]
        * chunk["se_paternal"]
        * chunk["se_maternal"]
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
    chunk["theta_population"] = chunk["theta_direct"] + theta_average_parental
    chunk["se_population"] = np.sqrt(var_population)
    return chunk


def standardize_population_source(source: Path, destination: Path) -> None:
    header = set(read_header(source))
    frequency = "f" if "f" in header else "freq"
    base = {"SNP", "A1", "A2", frequency}
    population = {"z_population", "PVAL_population", "n_population"}
    theta_population = {"theta_population", "se_population"}
    parental = {
        "theta_direct",
        "se_direct",
        "theta_paternal",
        "se_paternal",
        "theta_maternal",
        "se_maternal",
        "rg_direct_paternal",
        "rg_direct_maternal",
        "rg_paternal_maternal",
    }
    if population.issubset(header):
        mode = "ready"
        usecols = base | population
    elif theta_population.issubset(header):
        mode = "theta_population"
        usecols = base | theta_population
    elif parental.issubset(header):
        mode = "parental"
        usecols = base | parental
    else:
        missing = sorted((base | parental) - header)
        raise ValueError(
            "Cannot create population LDSC input; missing " + ", ".join(missing)
        )

    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(f"{destination}.tmp")
    wrote_header = False
    with gzip.open(temporary, "wt") as output:
        for chunk in pd.read_csv(
            source,
            sep=source_sep(source),
            usecols=sorted(usecols),
            chunksize=250_000,
            dtype={"SNP": str, "A1": str, "A2": str},
        ):
            source_snp = chunk["SNP"].astype(str)
            is_hm3_rsid = source_snp.isin(HM3_SNPS)
            mapped_snp = source_snp.map(HM3_POSITION_TO_SNP)
            chunk["SNP"] = source_snp.where(is_hm3_rsid, mapped_snp)
            chunk = chunk.loc[chunk["SNP"].notna()].copy()
            if chunk.empty:
                continue
            if frequency != "f":
                chunk = chunk.rename(columns={frequency: "f"})
            for column in chunk.columns:
                if column not in {"SNP", "A1", "A2"}:
                    chunk[column] = pd.to_numeric(chunk[column], errors="coerce")
            if mode == "parental":
                chunk = derive_population(chunk)
            if mode != "ready":
                chunk["z_population"] = safe_divide(
                    chunk["theta_population"], chunk["se_population"]
                )
                chunk["PVAL_population"] = erfc(
                    np.abs(chunk["z_population"]) / np.sqrt(2.0)
                )
                chunk["n_population"] = safe_divide(
                    1.0,
                    2.0
                    * chunk["f"]
                    * (1.0 - chunk["f"])
                    * np.square(chunk["se_population"]),
                )
            standardized = chunk[
                [
                    "SNP",
                    "A1",
                    "A2",
                    "f",
                    "z_population",
                    "PVAL_population",
                    "n_population",
                ]
            ].copy()
            valid = (
                standardized["SNP"].notna()
                & standardized["A1"].notna()
                & standardized["A2"].notna()
                & np.isfinite(standardized["f"])
                & (standardized["f"] > 0)
                & (standardized["f"] < 1)
                & np.isfinite(standardized["z_population"])
                & np.isfinite(standardized["PVAL_population"])
                & (standardized["PVAL_population"] > 0)
                & (standardized["PVAL_population"] <= 1)
                & np.isfinite(standardized["n_population"])
                & (standardized["n_population"] > 0)
            )
            standardized.loc[valid].to_csv(
                output,
                sep="\t",
                index=False,
                header=not wrote_header,
            )
            wrote_header = True
    if not wrote_header:
        raise NoHapMap3RowsError(
            f"No HapMap3 rsID rows available in the population statistics for {source}"
        )
    temporary.replace(destination)


def run_command(command: list[str], stdout_path: Path) -> None:
    env = os.environ.copy()
    env["PYTHONNOUSERSITE"] = "1"
    for variable in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        env[variable] = "1"
    with stdout_path.open("w") as stdout:
        subprocess.run(
            command,
            stdout=stdout,
            stderr=subprocess.STDOUT,
            check=True,
            env=env,
        )


def calculate(row: Dict[str, str], work_root: Path) -> Dict[str, object]:
    phenotype = row["phenotype"]
    input_key = row["input_key"]
    source = Path(row["source_file"])
    reference = REFERENCES[phenotype]
    ld_score_dir = EUR_LD
    work_dir = work_root / phenotype / input_key
    work_dir.mkdir(parents=True, exist_ok=True)
    munged_prefix = work_dir / "munged_population"
    munged = Path(f"{munged_prefix}.sumstats.gz")
    munge_done = work_dir / "munge.done"
    standardized = work_dir / "standardized_population.tsv.gz"
    standardized_done = work_dir / "standardized_population.done"
    result_prefix = work_dir / "refldsc"
    result_log = Path(f"{result_prefix}.log")
    result_metadata = work_dir / "ld_score_dir.txt"
    output: Dict[str, object] = {
        "phenotype": phenotype,
        "input_key": input_key,
        "source_file": str(source),
        "reference_file": str(reference),
        "ld_score_dir": str(ld_score_dir),
        "reference_rg": "",
        "reference_rg_se": "",
        "result_log": str(result_log),
        "result_source": "calculated",
        "status": "ok",
        "error": "",
    }

    try:
        metadata_matches = (
            result_metadata.exists()
            and result_metadata.read_text().strip() == str(ld_score_dir)
        )
        rg, rg_se = parse_rg(result_log) if metadata_matches else (None, None)
        if rg is None:
            if metadata_matches and has_rg_record(result_log):
                output["status"] = "no_estimate"
                output["error"] = "LDSC returned a non-finite genetic-correlation estimate"
                return output
            if not source.exists():
                raise FileNotFoundError(source)
            if not reference.exists():
                raise FileNotFoundError(reference)
            if not standardized.exists() or not standardized_done.exists():
                standardize_population_source(source, standardized)
                standardized_done.write_text("ok\n")
            if not munged.exists() or not munge_done.exists():
                run_command(
                    [
                        str(LDSC_PYTHON),
                        str(MUNGE),
                        "--sumstats",
                        str(standardized),
                        "--merge-alleles",
                        str(HM3),
                        "--out",
                        str(munged_prefix),
                        "--signed-sumstats",
                        "z_population,0",
                        "--p",
                        "PVAL_population",
                        "--N-col",
                        "n_population",
                        "--snp",
                        "SNP",
                        "--a1",
                        "A1",
                        "--a2",
                        "A2",
                        "--frq",
                        "f",
                    ],
                    work_dir / "munge.stdout.log",
                )
                munge_done.write_text("ok\n")
            run_command(
                [
                    str(LDSC_PYTHON),
                    str(LDSC),
                    "--rg",
                    f"{munged},{reference}",
                    "--ref-ld-chr",
                    f"{ld_score_dir}/",
                    "--w-ld-chr",
                    f"{ld_score_dir}/",
                    "--out",
                    str(result_prefix),
                ],
                work_dir / "ldsc.stdout.log",
            )
            result_metadata.write_text(f"{ld_score_dir}\n")
            rg, rg_se = parse_rg(result_log)
        if rg is None:
            output["status"] = "no_estimate"
            output["error"] = "LDSC completed without a genetic-correlation estimate"
        else:
            output["reference_rg"] = rg
            output["reference_rg_se"] = rg_se
    except NoHapMap3RowsError as exc:
        output["status"] = "no_estimate"
        output["error"] = str(exc)
    except Exception as exc:
        output["status"] = "error"
        output["error"] = f"{type(exc).__name__}: {exc}"
    return output


def read_done(path: Path) -> Dict[Tuple[str, str, str], Dict[str, str]]:
    if not path.exists():
        return {}
    with path.open() as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return {
            (row["phenotype"], row["input_key"], row["source_file"]): row
            for row in rows
            if (
                row.get("status") == "no_estimate"
                and "No HapMap3 rsID rows available" not in row.get("error", "")
            )
            or (
                row.get("status") == "ok"
                and clean_float(row.get("reference_rg")) is not None
                and clean_float(row.get("reference_rg_se")) is not None
            )
        }


def main() -> None:
    global HM3_SNPS, HM3_POSITION_TO_SNP
    args = parse_args()
    HM3_SNPS = load_hm3()
    HM3_POSITION_TO_SNP = load_hm3_position_map(HM3_SNPS)
    args.work_dir.mkdir(parents=True, exist_ok=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    done = read_done(args.output) if args.resume else {}
    with args.inventory.open() as handle:
        inventory = list(csv.DictReader(handle, delimiter="\t"))

    retained = []
    jobs = []
    for row in inventory:
        key = (row["phenotype"], row["input_key"], row["source_file"])
        if key in done:
            retained_row = done[key]
            if not retained_row.get("ld_score_dir"):
                retained_row["ld_score_dir"] = str(EUR_LD)
            wrong_calculated_ld = (
                retained_row.get("result_source") == "calculated"
                and retained_row.get("ld_score_dir") != str(EUR_LD)
            )
            if not wrong_calculated_ld:
                retained.append(retained_row)
                continue
        existing_rg = clean_float(row.get("reference_rg"))
        existing_se = clean_float(row.get("reference_rg_se"))
        if existing_rg is not None:
            retained.append(
                {
                    "phenotype": row["phenotype"],
                    "input_key": row["input_key"],
                    "source_file": row["source_file"],
                    "reference_file": str(REFERENCES[row["phenotype"]]),
                    "ld_score_dir": str(EUR_LD),
                    "reference_rg": existing_rg,
                    "reference_rg_se": "" if existing_se is None else existing_se,
                    "result_log": row.get("reference_rg_log", ""),
                    "result_source": "existing_source_log",
                    "status": "ok",
                    "error": "",
                }
            )
        else:
            jobs.append(row)

    all_rows = retained[:]
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        for row in retained:
            writer.writerow(row)
        handle.flush()

        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as executor:
            futures = {
                executor.submit(calculate, row, args.work_dir): row for row in jobs
            }
            for future in as_completed(futures):
                result = future.result()
                all_rows.append(result)
                writer.writerow(result)
                handle.flush()
                print(
                    f"[{result['status']}] {result['phenotype']} {result['input_key']}",
                    flush=True,
                )

    print(f"Wrote {len(all_rows)} rows to {args.output}", flush=True)


if __name__ == "__main__":
    main()
