#!/usr/bin/env python3
"""
Run LDSC SNP-heritability estimates for EA v2 cohort-level direct and
population effects, then compile the cohort-level estimates.

Some v2 cohort files contain direct, paternal, and maternal effects but no
explicit population effect. For those files, the population effect is derived as
direct + average parental/NTC effect, with the sampling variance calculated from
the available sampling correlations. This mirrors the derivation used in the
v2 SNIPar cohort-correlation runner.
"""

from __future__ import annotations

# Resolve external paths from the shared WF_* configuration.
import sys as _wf_sys
from pathlib import Path as _WfPath
_wf_sys.path.insert(0, str(_WfPath(__file__).resolve().parents[3]))
from config.paths import project_path, load_manifest


import argparse
import gzip
import json
import logging
import math
import subprocess
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_MANIFEST = PROJECT_ROOT / "scripts" / "usingpackage" / "v2_meta_inputfiles" / "ea_inputfiles_v2.json"
DEFAULT_OUT_DIR = PROJECT_ROOT / "processed" / "package_output" / "h2_meta_v2" / "ea"
DEFAULT_LDSC_PATH = Path(project_path('${WF_DATA_ROOT}/pub/software/ldsc'))
DEFAULT_REF_LD = Path(project_path('${WF_REFERENCE_ROOT}/ld_ref_panel/eur_w_ld_chr'))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--ldsc-path", type=Path, default=DEFAULT_LDSC_PATH)
    parser.add_argument("--python-bin", default="python2.7")
    parser.add_argument("--ref-ld-chr", type=Path, default=DEFAULT_REF_LD)
    parser.add_argument("--w-ld-chr", type=Path, default=DEFAULT_REF_LD)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--keep-going", action="store_true")
    parser.add_argument("--verbose", action="store_true")
    return parser.parse_args()


def configure_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(level=level, format="[%(levelname)s] %(message)s")


def p_from_z(z: pd.Series) -> pd.Series:
    values = pd.to_numeric(z, errors="coerce").to_numpy(dtype=float)
    p = np.array([math.erfc(abs(x) / math.sqrt(2.0)) if np.isfinite(x) else np.nan for x in values])
    return pd.Series(p, index=z.index)


def safe_divide(num: pd.Series, den: pd.Series) -> pd.Series:
    out = num / den
    out = out.where(np.isfinite(out), np.nan)
    return out


def read_header(path: Path) -> List[str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return handle.readline().strip().split()


def read_sumstats(path: Path, usecols: Iterable[str]) -> pd.DataFrame:
    available = set(read_header(path))
    cols = [col for col in usecols if col in available]
    return pd.read_table(path, sep=r"\s+", usecols=cols, engine="c")


def derive_population(df: pd.DataFrame) -> pd.DataFrame:
    required = [
        "theta_direct",
        "se_direct",
        "theta_paternal",
        "se_paternal",
        "theta_maternal",
        "se_maternal",
        "rg_direct_paternal",
        "rg_direct_maternal",
        "rg_paternal_maternal",
        "f",
    ]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError("Cannot derive population effect; missing " + ", ".join(missing))

    theta_avg = 0.5 * (df["theta_paternal"] + df["theta_maternal"])
    var_p = np.square(df["se_paternal"])
    var_m = np.square(df["se_maternal"])
    cov_pm = df["rg_paternal_maternal"] * df["se_paternal"] * df["se_maternal"]
    var_avg = 0.25 * (var_p + var_m + 2.0 * cov_pm)
    var_avg = np.where(var_avg < 0, np.nan, var_avg)

    var_direct = np.square(df["se_direct"])
    cov_dp = df["rg_direct_paternal"] * df["se_direct"] * df["se_paternal"]
    cov_dm = df["rg_direct_maternal"] * df["se_direct"] * df["se_maternal"]
    cov_d_avg = 0.5 * (cov_dp + cov_dm)
    var_pop = var_direct + var_avg + 2.0 * cov_d_avg
    var_pop = np.where(var_pop < 0, np.nan, var_pop)

    df["theta_population"] = df["theta_direct"] + theta_avg
    df["se_population"] = np.sqrt(var_pop)
    df["z_population"] = safe_divide(df["theta_population"], df["se_population"])
    df["PVAL_population"] = p_from_z(df["z_population"])
    df["n_population"] = safe_divide(1.0, 2.0 * df["f"] * (1.0 - df["f"]) * np.square(df["se_population"]))
    return df


def standardize_sumstats(src: Path, dest: Path) -> Dict[str, int]:
    base_cols = [
        "SNP",
        "A1",
        "A2",
        "f",
        "theta_direct",
        "se_direct",
        "z_direct",
        "PVAL_direct",
        "n_direct",
        "theta_population",
        "se_population",
        "z_population",
        "PVAL_population",
        "n_population",
        "theta_paternal",
        "se_paternal",
        "theta_maternal",
        "se_maternal",
        "rg_direct_paternal",
        "rg_direct_maternal",
        "rg_paternal_maternal",
    ]
    df = read_sumstats(src, base_cols)
    for col in df.columns:
        if col not in {"SNP", "A1", "A2"}:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    if "z_direct" not in df.columns and {"theta_direct", "se_direct"}.issubset(df.columns):
        df["z_direct"] = safe_divide(df["theta_direct"], df["se_direct"])
    if "PVAL_direct" not in df.columns:
        df["PVAL_direct"] = p_from_z(df["z_direct"])
    if "n_direct" not in df.columns:
        df["n_direct"] = safe_divide(1.0, 2.0 * df["f"] * (1.0 - df["f"]) * np.square(df["se_direct"]))

    if not {"z_population", "PVAL_population", "n_population"}.issubset(df.columns):
        if {"theta_population", "se_population"}.issubset(df.columns):
            df["z_population"] = safe_divide(df["theta_population"], df["se_population"])
            df["PVAL_population"] = p_from_z(df["z_population"])
            if "n_population" not in df.columns:
                df["n_population"] = safe_divide(
                    1.0,
                    2.0 * df["f"] * (1.0 - df["f"]) * np.square(df["se_population"]),
                )
        else:
            df = derive_population(df)

    out_cols = ["SNP", "A1", "A2", "f", "z_direct", "PVAL_direct", "n_direct", "z_population", "PVAL_population", "n_population"]
    missing = [col for col in out_cols if col not in df.columns]
    if missing:
        raise ValueError(f"{src} missing standardized columns: {', '.join(missing)}")

    out = df[out_cols].copy()
    before = len(out)
    numeric_cols = [col for col in out.columns if col not in {"SNP", "A1", "A2"}]
    for col in numeric_cols:
        out[col] = pd.to_numeric(out[col], errors="coerce")
    mask = (
        out["SNP"].notna()
        & out["A1"].notna()
        & out["A2"].notna()
        & (out["f"] > 0)
        & (out["f"] < 1)
        & np.isfinite(out["z_direct"])
        & np.isfinite(out["PVAL_direct"])
        & (out["PVAL_direct"] > 0)
        & (out["PVAL_direct"] <= 1)
        & np.isfinite(out["n_direct"])
        & (out["n_direct"] > 0)
        & np.isfinite(out["z_population"])
        & np.isfinite(out["PVAL_population"])
        & (out["PVAL_population"] > 0)
        & (out["PVAL_population"] <= 1)
        & np.isfinite(out["n_population"])
        & (out["n_population"] > 0)
    )
    out = out.loc[mask].copy()
    dest.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(dest, sep="\t", index=False, compression="gzip")
    return {"n_input": before, "n_output": len(out)}


def run_command(cmd: List[str], dry_label: str) -> None:
    logging.info("%s", " ".join(str(part) for part in cmd))
    subprocess.run(cmd, check=True)


def run_ldsc_for_cohort(args: argparse.Namespace, cohort: str, src: Path) -> Dict[str, object]:
    cohort_dir = args.out_dir / cohort
    standardized = cohort_dir / "ea_v2_h2_input.tsv.gz"
    if args.force or not standardized.exists():
        stats = standardize_sumstats(src, standardized)
        logging.info(
            "[%s] wrote standardized input with %d/%d rows",
            cohort,
            stats["n_output"],
            stats["n_input"],
        )
    else:
        logging.info("[%s] using existing standardized input: %s", cohort, standardized)

    for effect in ("direct", "population"):
        munged_prefix = cohort_dir / f"{effect}_munged"
        munged_file = munged_prefix.with_suffix(".sumstats.gz")
        if args.force or not munged_file.exists():
            run_command(
                [
                    args.python_bin,
                    str(args.ldsc_path / "munge_sumstats.py"),
                    "--sumstats",
                    str(standardized),
                    "--out",
                    str(munged_prefix),
                    "--N-col",
                    f"n_{effect}",
                    "--p",
                    f"PVAL_{effect}",
                    "--signed-sumstats",
                    f"z_{effect},0",
                    "--snp",
                    "SNP",
                    "--a1",
                    "A1",
                    "--a2",
                    "A2",
                ],
                f"munge {cohort} {effect}",
            )
        else:
            logging.info("[%s/%s] using existing munged file: %s", cohort, effect, munged_file)

        h2_prefix = cohort_dir / f"{effect}_h2"
        h2_log = h2_prefix.with_suffix(".log")
        if args.force or not h2_log.exists():
            run_command(
                [
                    args.python_bin,
                    str(args.ldsc_path / "ldsc.py"),
                    "--h2",
                    str(munged_file),
                    "--ref-ld-chr",
                    str(args.ref_ld_chr) + "/",
                    "--w-ld-chr",
                    str(args.w_ld_chr) + "/",
                    "--out",
                    str(h2_prefix),
                ],
                f"ldsc h2 {cohort} {effect}",
            )
        else:
            logging.info("[%s/%s] using existing LDSC log: %s", cohort, effect, h2_log)

    return parse_cohort_logs(cohort, cohort_dir, src)


def parse_h2_log(path: Path) -> Tuple[float, float]:
    h2_est = math.nan
    h2_se = math.nan
    with path.open() as handle:
        for line in handle:
            if line.startswith("Total Observed scale h2:"):
                value = line.split(":", 1)[1].strip()
                h2_est = float(value.split("(")[0].strip())
                h2_se = float(value.split("(")[1].split(")")[0].strip())
                break
    return h2_est, h2_se


def parse_cohort_logs(cohort: str, cohort_dir: Path, src: Path) -> Dict[str, object]:
    direct_h2, direct_h2_se = parse_h2_log(cohort_dir / "direct_h2.log")
    population_h2, population_h2_se = parse_h2_log(cohort_dir / "population_h2.log")
    return {
        "phenotype": "ea",
        "cohort": cohort,
        "direct_h2": direct_h2,
        "direct_h2_se": direct_h2_se,
        "population_h2": population_h2,
        "population_h2_se": population_h2_se,
        "source": str(src),
    }


def main() -> None:
    args = parse_args()
    configure_logging(args.verbose)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    manifest = load_manifest(args.manifest)

    records: List[Dict[str, object]] = []
    errors: List[Dict[str, str]] = []
    for cohort, entry in manifest.items():
        src = Path(entry.get("path2file", ""))
        if not src.exists():
            errors.append({"cohort": cohort, "source": str(src), "error": "missing source"})
            if not args.keep_going:
                raise FileNotFoundError(src)
            continue
        try:
            logging.info("Processing %s", cohort)
            records.append(run_ldsc_for_cohort(args, cohort, src))
        except Exception as exc:
            logging.exception("Failed %s", cohort)
            errors.append({"cohort": cohort, "source": str(src), "error": repr(exc)})
            if not args.keep_going:
                raise

    dat = pd.DataFrame.from_records(records)
    out_tsv = args.out_dir / "h2_est_ea_v2.tsv"
    dat.to_csv(out_tsv, sep="\t", index=False)
    try:
        dat.to_excel(args.out_dir / "h2_est_ea_v2.xlsx", index=False)
    except Exception as exc:
        logging.warning("Could not write xlsx output: %r", exc)

    err = pd.DataFrame.from_records(errors)
    err.to_csv(args.out_dir / "h2_est_ea_v2_errors.tsv", sep="\t", index=False)
    logging.info("Wrote %s", out_tsv)
    logging.info("Recorded %d successful cohorts and %d errors", len(records), len(errors))


if __name__ == "__main__":
    main()
