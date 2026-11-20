#!/usr/bin/env python3
"""Rerun MCS PGS regressions from existing scores and collect aggregate ratios.

Run in an authorized data environment, where the participant-level inputs remain.  The output tree is
new and contains only regression summaries, logs, and a reproducibility manifest.
Supply a staged snipar source root and CLI; no installed package is changed.
"""

# Resolve external paths from the shared WF_* configuration.
import sys as _wf_sys
from pathlib import Path as _WfPath
_wf_sys.path.insert(0, str(_WfPath(__file__).resolve().parents[2]))
from config.paths import project_path


import argparse
import concurrent.futures
import csv
import datetime
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import subprocess
import sys


PROJECT_ROOT = Path(project_path('${WF_PROJECT_ROOT}'))
PRIVATE_ROOT = Path(project_path('${WF_DATA_ROOT}/mcs/private/latest'))
VALIDATIONS = [
    ("adhd", "adhd"), ("agemenarche", "agemenarche"), ("bmi", "bmi"),
    ("cognition", "cognition"),
    ("cognition", "cogverb"), ("cognition", "ea"), ("depsymp", "depsymp"),
    ("dpw", "dpw"), ("ea", "cognition"), ("ea", "cogverb"), ("ea", "ea"),
    ("eversmoker", "eversmoker"),
    ("height", "height"), ("hhincome", "hhincome"),
    ("neuroticism", "neuroticism"), ("health", "health"), ("swb", "swb"),
]
OUTPUT_COLUMNS = [
    "pgi_code", "validation_code", "weight_type", "direct_population_ratio",
    "direct_population_ratio_se", "direct_effect", "population_effect",
    "direct_effect_se", "population_effect_se", "sampling_covariance",
    "sampling_correlation", "sample_n", "status", "ratio_model", "method",
    "source_file", "optimizer",
]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=PROJECT_ROOT)
    parser.add_argument("--private-root", type=Path, default=PRIVATE_ROOT)
    parser.add_argument("--output-root", type=Path)
    parser.add_argument("--snipar-root", type=Path, required=True)
    parser.add_argument("--pgs-cli", type=Path, required=True)
    parser.add_argument("--logistic-runner", type=Path)
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--only", nargs="+", help="Optional PGI codes for a subset rerun")
    parser.add_argument("--linear-only", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--aggregate-only", action="store_true")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.only and set(args.only) - {pgi for pgi, _ in VALIDATIONS}:
        parser.error("Unknown PGI code in --only")
    args.output_root = args.output_root or (
        args.project_root / "processed/mcs_pgs_direct_population_ratio_20260908"
    )
    args.logistic_runner = args.logistic_runner or (
        args.project_root / "scripts/fpgs/run_logistic_lmm.R"
    )
    return args


def make_tasks(args):
    phen_root = args.private_root / "raw/downloaded/NCDS_SFTP_1TB_1/imputed"
    tasks = []
    for pgi, outcome in VALIDATIONS:
        if args.only and pgi not in args.only:
            continue
        if args.linear_only and outcome == "eversmoker":
            continue
        for score_type in ("direct", "population"):
            prefix = args.output_root / pgi / score_type / outcome / "snipar_pgs"
            score = args.private_root / "processed/pgs/v2_nomcs" / score_type / (pgi + ".pgs.txt")
            covariates = phen_root / "phen/covar_reduced.txt"
            if outcome == "agemenarche":
                covariates = args.private_root / "processed/pgs/v2_nomcs/agemenarche.covar_rank_complete.txt"
            phenotype = phen_root / "phen/phenotypes.txt"
            grm = phen_root / "king/mcs_all_sample.seg"
            logistic = outcome == "eversmoker"
            if logistic:
                command = [
                    args.rscript, "--vanilla", str(args.logistic_runner),
                    "--pgs", str(score), "--phenofile", str(phenotype),
                    "--phenoname", outcome, "--covar", str(covariates),
                    "--dataset", "mcs", "--outpath", str(prefix), "--nAGQ", "1",
                    "--ratio", "true",
                ]
            else:
                command = [
                    args.python, str(args.pgs_cli), str(prefix), "--pgs", str(score),
                    "--covar", str(covariates), "--phenofile", str(phenotype),
                    "--phen", outcome, "--grm", str(grm), "--scale_phen",
                ]
            tasks.append({
                "pgi_code": pgi, "validation_code": outcome, "weight_type": score_type,
                "prefix": str(prefix), "command": command,
                "ratio_model": "Logistic mixed model" if logistic else "Linear mixed model",
                "input_files": [str(score), str(covariates), str(phenotype)] + ([] if logistic else [str(grm)]),
            })
    return tasks


def read_ratio(task):
    path = Path(task["prefix"] + ".direct_population_ratio.txt")
    with path.open() as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    if len(records) != 1:
        raise ValueError("Expected one ratio record: {}".format(path))
    result = records[0]
    required = {"ratio", "se", "direct", "population", "direct_se", "population_se",
                "covariance", "sampling_correlation", "n", "status", "method"}
    if required - result.keys():
        raise ValueError("Missing ratio fields in {}: {}".format(path, sorted(required - result.keys())))
    if result["status"] == "ok":
        for key in required - {"status", "method"}:
            if not math.isfinite(float(result[key])):
                raise ValueError("Nonfinite {} in {}".format(key, path))
        if float(result["se"]) < 0:
            raise ValueError("Negative ratio SE in {}".format(path))
    record = {key: task[key] for key in ("pgi_code", "validation_code", "weight_type", "ratio_model")}
    rename = {
        "ratio": "direct_population_ratio", "se": "direct_population_ratio_se",
        "direct": "direct_effect", "population": "population_effect",
        "direct_se": "direct_effect_se", "population_se": "population_effect_se",
        "covariance": "sampling_covariance", "sampling_correlation": "sampling_correlation",
        "n": "sample_n", "status": "status", "method": "method",
    }
    record.update({target: result[source] for source, target in rename.items()})
    record["source_file"] = str(path)
    return record


def robust_scipy_optimize(self):
    """Fallback for the unchanged REML objective after a normal optimizer failure."""
    import numpy as np
    from scipy.optimize import minimize

    yvar = self.y.var()
    lower = 0.00001 * yvar
    bounds = [(lower, yvar)] * self.n_varcomps

    def objective(values):
        self._varcomps = tuple(values)
        return -self.reml_loglik

    starts = [np.array(self._varcomps), np.repeat(yvar / self.n_varcomps, self.n_varcomps)]
    if self.n_varcomps == 3:
        starts.extend(yvar * np.array(values) for values in (
            [0.25, 0.05, 0.70], [0.45, 0.01, 0.54], [0.10, 0.10, 0.80]
        ))
    for attempt, start in enumerate(starts, 1):
        result = minimize(
            objective, np.clip(start, lower * 1.01, yvar * 0.99999),
            method="L-BFGS-B", bounds=bounds,
            options={"maxls": 200, "maxiter": 2000, "ftol": 1e-12},
        )
        print("Robust optimizer attempt {}: success={} message={} objective={}".format(
            attempt, result.success, result.message, result.fun), flush=True)
        if result.success and np.isfinite(result.fun):
            self.optimized = True
            self._varcomps = tuple(result.x)
            return
    raise RuntimeError("No robust L-BFGS-B attempt converged")


def run_task(task, args, environment):
    task = dict(task)
    prefix = Path(task["prefix"])
    prefix.parent.mkdir(parents=True, exist_ok=True)
    ratio_path = Path(str(prefix) + ".direct_population_ratio.txt")
    if args.resume and ratio_path.exists():
        try:
            read_ratio(task)
        except (OSError, ValueError):
            stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S%f")
            ratio_path.rename(Path(str(prefix) + ".invalid_ratio_" + stamp + ".txt"))
        else:
            task.update(status="complete", optimizer="previous_run")
            return task
    log_path = Path(str(prefix) + ".log")
    if log_path.exists():
        if not args.resume:
            raise FileExistsError("Output exists; use --resume or a new --output-root: {}".format(prefix))
        stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S%f")
        log_path.rename(Path(str(prefix) + ".previous_run_" + stamp + ".log"))
    task["started_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    with log_path.open("w") as log:
        result = subprocess.run(task["command"], stdout=log, stderr=subprocess.STDOUT, env=environment)
    task["optimizer"] = "bobyqa" if task["validation_code"] == "eversmoker" else "standard"
    if result.returncode and task["validation_code"] != "eversmoker":
        failure = log_path.read_text(errors="replace")
        if any(term in failure.lower() for term in (
            "optimization", "optimisation", "optimizer", "l-bfgs",
            "abnormal_termination", "minimize failed", "trying a reduced model",
        )):
            log_path.rename(Path(str(prefix) + ".standard_optimizer_failed.log"))
            command = [args.python, str(Path(__file__).resolve()), "--_robust-pgs", str(args.pgs_cli)]
            command.extend(task["command"][2:])
            with log_path.open("w") as log:
                result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=environment)
            task["optimizer"] = "robust_L-BFGS-B"
            task["retry_command"] = command
    task["returncode"] = result.returncode
    task["finished_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    task["status"] = "complete" if result.returncode == 0 else "failed"
    if not result.returncode:
        try:
            read_ratio(task)
        except (ValueError, OSError) as error:
            task.update(status="failed", error=str(error))
    print("{} {} {} {}".format(task["status"], task["pgi_code"], task["weight_type"], task["validation_code"]), flush=True)
    return task


def write_manifest(args, tasks, environment):
    code_paths = [Path(__file__), args.pgs_cli, args.logistic_runner,
                  args.logistic_runner.parent / "logistic_direct_population_ratio.R",
                  args.snipar_root / "snipar/pgs.py"]
    manifest_path = args.output_root / "manifest.json"
    if manifest_path.is_file():
        previous = json.loads(manifest_path.read_text())
        current_prefixes = {task["prefix"] for task in tasks}
        tasks = previous.get("tasks", []) if not tasks else (
            [task for task in previous.get("tasks", []) if task["prefix"] not in current_prefixes] + tasks
        )
    manifest = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "scope": "MCS v2 no-MCS existing-score regression rerun; no PGS recomputation",
        "snipar_root": str(args.snipar_root), "python": args.python,
        "thread_environment": {key: environment[key] for key in (
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS", "PYTHONPATH"
        )},
        "source_sha256": {str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in code_paths if path.is_file()},
        "tasks": tasks,
    }
    temporary = args.output_root / "manifest.json.tmp"
    temporary.write_text(json.dumps(manifest, indent=2) + "\n")
    temporary.replace(manifest_path)


def aggregate(args, tasks):
    records = []
    errors = []
    for task in tasks:
        try:
            record = read_ratio(task)
            record["optimizer"] = task.get("optimizer", "previous_run")
            records.append(record)
        except (ValueError, OSError) as error:
            errors.append(str(error))
    name = "direct_population_ratios.tsv" if not errors else "direct_population_ratios.partial.tsv"
    with (args.output_root / name).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    if errors:
        raise RuntimeError("Incomplete result set:\n" + "\n".join(errors))
    print("Wrote {} aggregate ratio rows to {}".format(len(records), args.output_root / name))


def main():
    args = parse_args()
    tasks = make_tasks(args)
    if args.dry_run:
        print(json.dumps(tasks, indent=2))
        return
    environment = os.environ.copy()
    environment["PYTHONPATH"] = str(args.snipar_root) + (
        os.pathsep + environment["PYTHONPATH"] if environment.get("PYTHONPATH") else ""
    )
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        environment[key] = "1"
    args.output_root.mkdir(parents=True, exist_ok=True)
    if args.aggregate_only:
        aggregate(args, tasks)
        return
    required = {path for task in tasks for path in task["input_files"]}
    required.update([str(args.pgs_cli), str(args.snipar_root / "snipar/pgs.py")])
    if any(task["validation_code"] == "eversmoker" for task in tasks):
        required.add(str(args.logistic_runner))
        required.add(str(args.logistic_runner.parent / "logistic_direct_population_ratio.R"))
    missing = sorted(path for path in required if not Path(path).is_file())
    if missing:
        raise FileNotFoundError("Required existing input or code file missing:\n" + "\n".join(missing))
    write_manifest(args, tasks, environment)
    finished = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as executor:
        futures = {executor.submit(run_task, task, args, environment): task for task in tasks}
        for future in concurrent.futures.as_completed(futures):
            task = futures[future]
            try:
                completed = future.result()
            except Exception as error:
                completed = dict(task, status="failed", error=str(error))
                print("FAILED {}: {}".format(task["prefix"], error), flush=True)
            finished.append(completed)
            write_manifest(args, finished + [task for task in tasks if task["prefix"] not in {done["prefix"] for done in finished}], environment)
    finished.sort(key=lambda task: next(index for index, planned in enumerate(tasks) if planned["prefix"] == task["prefix"]))
    write_manifest(args, finished, environment)
    aggregate(args, finished)
    if any(task["status"] != "complete" for task in finished):
        raise RuntimeError("At least one task failed; inspect manifest.json")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--_robust-pgs":
        from snipar import slmm
        slmm.LinearMixedModel.scipy_optimize = robust_scipy_optimize
        cli = sys.argv[2]
        sys.argv = [cli] + sys.argv[3:]
        runpy.run_path(cli, run_name="__main__")
    else:
        main()
