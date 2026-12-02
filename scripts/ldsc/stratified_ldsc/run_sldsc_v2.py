#!/usr/bin/env python3
"""Run the EA and height S-LDSC analyses with v2 meta-analysis sumstats."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path


PHENOTYPES = ("ea", "height")
EFFECTS = ("direct", "population")
CAHOY_LABELS = {1: "Astrocytes", 2: "Oligodendrocytes", 3: "Neurons"}


@dataclass(frozen=True)
class Job:
    phenotype: str
    effect: str
    model: str
    out_prefix: Path
    command: tuple[str, ...]


def project_root() -> Path:
    return Path(__file__).resolve().parents[3]


def parse_args() -> argparse.Namespace:
    root = project_root()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--phenotypes",
        nargs="+",
        choices=PHENOTYPES,
        default=list(PHENOTYPES),
        help="phenotypes to run (default: ea height)",
    )
    parser.add_argument(
        "--effects",
        nargs="+",
        choices=EFFECTS,
        default=list(EFFECTS),
        help="effect types to run (default: direct population)",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="maximum concurrent LDSC processes (default: 1)",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="rerun jobs whose .results output already exists",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="validate inputs and print commands without running LDSC",
    )
    parser.add_argument(
        "--python",
        type=Path,
        default=Path(os.environ.get("WF_LDSC_PYTHON", sys.executable)),
        help="Python interpreter with LDSC dependencies (default: WF_LDSC_PYTHON or the current interpreter)",
    )
    parser.add_argument(
        "--ldsc",
        type=Path,
        default=root / "data" / "ldsc_baseline" / "ldsc_cbiit_patched" / "ldsc.py",
        help="path to ldsc.py",
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=root / "processed" / "genomic_sem_local" / "single_trait_v2_filters",
        help="directory containing <phenotype>/<effect>.sumstats.gz from v2 preparation",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=root / "processed" / "ldsc" / "stratified_ldsc_v2",
        help="analysis output directory",
    )
    args = parser.parse_args()
    args.python = Path(shutil.which(str(args.python)) or str(args.python)).expanduser().resolve()
    return args


def assert_exists(path: Path) -> None:
    if not path.exists():
        raise FileNotFoundError(path)


def validate_inputs(root: Path, args: argparse.Namespace) -> None:
    assert_exists(args.python)
    assert_exists(args.ldsc)

    baseline = root / "data" / "ldsc_baseline" / "extracted" / "baselineLD."
    frequency = (
        root
        / "data"
        / "ldsc_baseline"
        / "extracted"
        / "1000G_Phase3_frq"
        / "1000G.EUR.QC."
    )
    weights = (
        root
        / "data"
        / "ldsc_baseline"
        / "extracted"
        / "1000G_Phase3_weights_hm3_no_MHC"
        / "weights.hm3_noMHC."
    )
    cahoy = root / "data" / "ldsc_cahoy"

    for phenotype in args.phenotypes:
        for effect in args.effects:
            assert_exists(args.input_dir / phenotype / f"{effect}.sumstats.gz")

    for chromosome in range(1, 23):
        assert_exists(Path(f"{baseline}{chromosome}.l2.ldscore.gz"))
        assert_exists(Path(f"{baseline}{chromosome}.l2.M"))
        assert_exists(Path(f"{baseline}{chromosome}.l2.M_5_50"))
        assert_exists(Path(f"{baseline}{chromosome}.annot.gz"))
        assert_exists(Path(f"{frequency}{chromosome}.frq"))
        assert_exists(Path(f"{weights}{chromosome}.l2.ldscore.gz"))
        for cahoy_id in (*CAHOY_LABELS, "control"):
            prefix = cahoy / f"Cahoy.{cahoy_id}.{chromosome}.l2"
            assert_exists(Path(f"{prefix}.ldscore.gz"))
            assert_exists(Path(f"{prefix}.M"))
            assert_exists(Path(f"{prefix}.M_5_50"))
            assert_exists(cahoy / f"Cahoy.{cahoy_id}.{chromosome}.annot.gz")


def build_jobs(root: Path, args: argparse.Namespace) -> list[Job]:
    baseline = root / "data" / "ldsc_baseline" / "extracted" / "baselineLD."
    frequency = (
        root
        / "data"
        / "ldsc_baseline"
        / "extracted"
        / "1000G_Phase3_frq"
        / "1000G.EUR.QC."
    )
    weights = (
        root
        / "data"
        / "ldsc_baseline"
        / "extracted"
        / "1000G_Phase3_weights_hm3_no_MHC"
        / "weights.hm3_noMHC."
    )
    cahoy = root / "data" / "ldsc_cahoy"
    jobs: list[Job] = []

    for phenotype in args.phenotypes:
        for effect in args.effects:
            sumstats = args.input_dir / phenotype / f"{effect}.sumstats.gz"
            out_dir = args.output_dir / phenotype
            common = (
                str(args.python),
                str(args.ldsc),
                "--h2",
                str(sumstats),
                "--frqfile-chr",
                str(frequency),
                "--w-ld-chr",
                str(weights),
                "--overlap-annot",
                "--print-coefficients",
                "--print-delete-vals",
            )

            baseline_out = out_dir / f"{effect}.baselineLD"
            jobs.append(
                Job(
                    phenotype=phenotype,
                    effect=effect,
                    model="baselineLD_v2.2",
                    out_prefix=baseline_out,
                    command=common
                    + (
                        "--ref-ld-chr",
                        str(baseline),
                        "--out",
                        str(baseline_out),
                    ),
                )
            )

            for cahoy_id, label in CAHOY_LABELS.items():
                out_prefix = out_dir / f"{effect}.cahoy.{cahoy_id}.control"
                reference = ",".join(
                    (
                        str(cahoy / f"Cahoy.{cahoy_id}."),
                        str(cahoy / "Cahoy.control."),
                        str(baseline),
                    )
                )
                jobs.append(
                    Job(
                        phenotype=phenotype,
                        effect=effect,
                        model=f"Cahoy_{label}_with_control_and_baselineLD_v2.2",
                        out_prefix=out_prefix,
                        command=common
                        + (
                            "--ref-ld-chr",
                            reference,
                            "--out",
                            str(out_prefix),
                        ),
                    )
                )
    return jobs


def run_job(job: Job, force: bool, dry_run: bool) -> dict[str, object]:
    results_path = Path(f"{job.out_prefix}.results")
    runner_log = Path(f"{job.out_prefix}.runner.log")
    job.out_prefix.parent.mkdir(parents=True, exist_ok=True)

    record: dict[str, object] = {
        **asdict(job),
        "out_prefix": str(job.out_prefix),
        "command": list(job.command),
    }
    if results_path.exists() and results_path.stat().st_size > 0 and not force:
        print(f"SKIP  {job.phenotype} {job.effect} {job.model}", flush=True)
        record.update(status="skipped", elapsed_seconds=0.0)
        return record

    print(f"START {job.phenotype} {job.effect} {job.model}", flush=True)
    if dry_run:
        print("  " + " ".join(job.command), flush=True)
        record.update(status="dry_run", elapsed_seconds=0.0)
        return record

    env = os.environ.copy()
    env.pop("LDSC_TOTAL_H2_ONLY", None)
    start = time.monotonic()
    with runner_log.open("w", encoding="utf-8") as log_handle:
        completed = subprocess.run(
            job.command,
            cwd=project_root(),
            env=env,
            stdout=log_handle,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
    elapsed = time.monotonic() - start
    if completed.returncode != 0 or not results_path.exists():
        raise RuntimeError(
            f"LDSC failed for {job.phenotype} {job.effect} {job.model}; "
            f"see {runner_log}"
        )
    print(
        f"DONE  {job.phenotype} {job.effect} {job.model} ({elapsed:.1f}s)",
        flush=True,
    )
    record.update(status="completed", elapsed_seconds=round(elapsed, 3))
    return record


def main() -> None:
    args = parse_args()
    if args.jobs < 1:
        raise ValueError("--jobs must be at least 1")
    root = project_root()
    args.output_dir = args.output_dir.resolve()
    validate_inputs(root, args)
    jobs = build_jobs(root, args)
    records: list[dict[str, object]] = []

    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        futures = {
            executor.submit(run_job, job, args.force, args.dry_run): job for job in jobs
        }
        for future in as_completed(futures):
            records.append(future.result())

    if not args.dry_run:
        manifest = {
            "analysis": "S-LDSC functional enrichment using v2 meta-analysis sumstats",
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "baseline_model": "baselineLD v2.2",
            "cahoy_model": "cell-specific annotation + Cahoy gene control + baselineLD v2.2",
            "phenotypes": args.phenotypes,
            "effects": args.effects,
            "jobs": records,
        }
        args.output_dir.mkdir(parents=True, exist_ok=True)
        manifest_path = args.output_dir / "run_manifest.json"
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote {manifest_path}", flush=True)


if __name__ == "__main__":
    main()
