#!/usr/bin/env python3
"""Construct manuscript MCS PGI weights and scores from configured external inputs.

The plan is intentionally limited to the thirteen submitted PGIs and two effect
types. It does not perform phenotype processing or regression. No shell is used.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
TRAITS = ("adhd", "agemenarche", "bmi", "cognition", "depsymp", "dpw", "ea",
          "eversmoker", "health", "height", "hhincome", "neuroticism", "swb")
EFFECTS = ("direct", "population")
CHROMOSOMES = tuple(range(1, 23))
MEDIAN_TOKEN = "--n_gwas={median_n}"


def path_value(value, base):
    if not isinstance(value, str) or not value.strip():
        raise ValueError("Expected a nonempty path string")
    path = Path(value).expanduser()
    return str(path.resolve() if path.is_absolute() else (base / path).resolve())


def command_value(value, name, base):
    if not isinstance(value, list) or not value or not all(isinstance(x, str) and x for x in value):
        raise ValueError(f"tools.{name} must be a nonempty JSON array of command arguments")
    result = list(value)
    for index, item in enumerate(result):
        if "/" in item or item.startswith(".") or (index > 0 and item.endswith(".py")):
            result[index] = path_value(item, base)
    return result


def load_config(path):
    path = Path(path).resolve()
    raw = json.loads(path.read_text())
    if raw.get("schema_version") != 1:
        raise ValueError("schema_version must be 1")
    if raw.get("discovery_sample") != "eur_meta_excluding_mcs":
        raise ValueError("discovery_sample must explicitly be eur_meta_excluding_mcs")
    if not isinstance(raw.get("discovery_provenance"), str) or not raw["discovery_provenance"].strip():
        raise ValueError("discovery_provenance must identify the leave-MCS-out inputs")
    if set(raw.get("sumstats", {})) != set(TRAITS):
        raise ValueError("sumstats must contain exactly the thirteen submitted PGI trait codes")
    tools = raw.get("tools", {})
    if set(tools) != {"analysis_python", "prscs", "snipar_python"}:
        raise ValueError("tools must define analysis_python, prscs and snipar_python")
    base = path.parent
    config = {
        "config_file": str(path),
        "discovery_provenance": raw["discovery_provenance"],
        "output_root": path_value(raw.get("output_root"), base),
        "ld_reference": path_value(raw.get("ld_reference"), base),
        "sumstats": {trait: path_value(raw["sumstats"][trait], base) for trait in TRAITS},
        "tools": {name: command_value(tools[name], name, base) for name in tools},
    }
    genotypes = raw.get("genotypes", {})
    if genotypes.get("snp_id_format") != "chrpos":
        raise ValueError("The submitted MCS workflow requires snp_id_format=chrpos")
    for key in ("bed_prefix", "imputed_parent_prefix"):
        value = path_value(genotypes.get(key), base)
        if value.count("@") != 1:
            raise ValueError(f"genotypes.{key} must contain one @ chromosome placeholder")
        if value.endswith((".bed", ".hdf5")):
            raise ValueError(f"genotypes.{key} is a prefix, without a file extension")
        config[key] = value
    threads = raw.get("threads", 1)
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    config["threads"] = threads
    return config


def make_plan(config, stage="all", traits=TRAITS):
    if stage not in {"weights", "scores", "all"}:
        raise ValueError("stage must be weights, scores or all")
    if not traits or len(set(traits)) != len(traits) or set(traits) - set(TRAITS):
        raise ValueError("traits must be a nonempty unique subset of the submitted PGIs")
    out = Path(config["output_root"])
    steps = []
    analysis = config["tools"]["analysis_python"]

    def command(label, argv, outputs, **extra):
        steps.append(dict(action="command", label=label, argv=[str(x) for x in argv],
                          outputs=[str(x) for x in outputs], **extra))

    for trait in traits:
        for effect in EFFECTS:
            key = f"{trait}/{effect}"
            work = out / "weights" / trait / effect
            weights = work / "weights"
            prefix = weights / "meta_weights"
            formatted = weights / "meta_weights_for_snipar.sidchrpos.txt"
            if stage in {"weights", "all"}:
                summary = config["sumstats"][trait]
                command(key + "/format_summary", analysis + [str(ROOT / "scripts/prscs/format_gwas.py"),
                        summary, "--effecttype", effect, "--outpath", str(work / "meta.sumstats"),
                        "--bimout", str(work / "validation.bim")],
                        [work / "meta.sumstats", work / "validation.bim"])
                median = work / f"{effect}_median_n.txt"
                command(key + "/effective_n", analysis + [str(ROOT / "scripts/prscs/get_median_n.py"),
                        "--sumstats", summary, "--effect", effect, "--pheno", trait,
                        "--outpath", str(work)], [median])
                chromosome_files = []
                for chrom in CHROMOSOMES:
                    expected = Path(str(prefix) + f"_pst_eff_a1_b0.5_phiauto_chr{chrom}.txt")
                    chromosome_files.append(str(expected))
                    command(key + f"/prscs_chr{chrom}", config["tools"]["prscs"] + [
                        f"--ref_dir={config['ld_reference']}", f"--bim_prefix={work / 'validation'}",
                        f"--sst_file={work / 'meta.sumstats'}", MEDIAN_TOKEN, f"--chrom={chrom}",
                        "--seed=1", f"--out_dir={prefix}"], [expected], median_n_file=str(median))
                combined = weights / "meta_weights.snpRes"
                steps.append(dict(action="concatenate_weights", label=key + "/combine_weights",
                                  inputs=chromosome_files, outputs=[str(combined)]))
                command(key + "/format_weights", analysis + [str(ROOT / "scripts/fpgs/format_weights.py"),
                        str(combined), "--chr", "0", "--pos", "2", "--rsid", "1",
                        "--a1", "3", "--a2", "4", "--beta", "5", "--prscs",
                        "--sid-as-chrpos", "--outfileprefix", str(formatted)[:-4]], [formatted])
            if stage in {"scores", "all"}:
                score = out / "scores" / effect / trait
                command(key + "/score", config["tools"]["snipar_python"] + [
                    str(ROOT / "tools/snipar_latest/snipar/scripts/pgs.py"), str(score),
                    "--bed", config["bed_prefix"], "--imp", config["imputed_parent_prefix"],
                    "--chr_range", "1-22", "--weights", str(formatted),
                    "--SNP", "sid", "--beta_col", "ldpred_beta", "--A1", "nt1", "--A2", "nt2",
                    "--scale_pgs", "--threads", str(config["threads"])], [str(score) + ".pgs.txt"],
                    environment={"PYTHONPATH": str(ROOT / "tools/snipar_latest")})
    return dict(schema_version=1, stage=stage, traits=list(traits), effects=list(EFFECTS),
                discovery_sample="eur_meta_excluding_mcs", discovery_provenance=config["discovery_provenance"],
                output_root=str(out), steps=steps)


def validate_inputs(config, plan):
    """Check supplied inputs without running scientific code or creating outputs."""
    needed = []
    if plan["stage"] in {"weights", "all"}:
        needed.extend(config["sumstats"][trait] for trait in plan["traits"])
        ref = Path(config["ld_reference"])
        if not ref.is_dir():
            raise ValueError(f"Missing PRS-CS LD reference directory: {ref}")
        for chrom in CHROMOSOMES:
            needed.append(str(ref / f"ldblk_ukbb_chr{chrom}.hdf5"))
        needed.append(str(ref / "snpinfo_ukbb_hm3"))
    if plan["stage"] in {"scores", "all"}:
        for chrom in CHROMOSOMES:
            base = config["bed_prefix"].replace("@", str(chrom))
            needed.extend(base + suffix for suffix in (".bed", ".bim", ".fam"))
            needed.append(config["imputed_parent_prefix"].replace("@", str(chrom)) + ".hdf5")
        needed.append(str(ROOT / "tools/snipar_latest/snipar/scripts/pgs.py"))
        if plan["stage"] == "scores":
            for trait in plan["traits"]:
                for effect in EFFECTS:
                    needed.append(str(Path(config["output_root"]) / "weights" / trait / effect /
                                      "weights/meta_weights_for_snipar.sidchrpos.txt"))
    missing = [path for path in needed if not Path(path).is_file() or Path(path).stat().st_size == 0]
    if missing:
        raise ValueError("Missing or empty input files:\n" + "\n".join(missing))
    for step in plan["steps"]:
        if step["action"] != "command":
            continue
        exe = step["argv"][0]
        if not (Path(exe).is_file() if "/" in exe else shutil.which(exe)):
            raise ValueError(f"Executable not found: {exe}")
        for arg in step["argv"][1:]:
            if arg.endswith(".py") and not Path(arg).is_file():
                raise ValueError(f"Script not found: {arg}")
    if plan["stage"] in {"weights", "all"}:
        fields = {"SNP", "A1", "A2", "chromosome", "pos"}
        fields.update(f"{effect}_{suffix}" for effect in EFFECTS for suffix in ("Beta", "N"))
        for trait in plan["traits"]:
            path = config["sumstats"][trait]
            opener = gzip.open if path.endswith(".gz") else open
            with opener(path, "rt") as handle:
                header = set(handle.readline().split())
            if fields - header:
                raise ValueError(f"{trait} summary input lacks columns: {sorted(fields - header)}")
            for effect in EFFECTS:
                if not {f"{effect}_P", f"{effect}_pval"} & header:
                    raise ValueError(f"{trait} summary input requires {effect}_P or {effect}_pval")
    return {"validated_input_count": len(set(needed)), "methodological_note":
            "File checks do not verify the scientific provenance of leave-MCS-out inputs."}


def resolved_argv(step):
    argv = list(step["argv"])
    if "median_n_file" in step:
        text = Path(step["median_n_file"]).read_text().strip()
        try:
            value = int(text)
        except ValueError as error:
            raise ValueError(f"Invalid effective N in {step['median_n_file']}") from error
        if value <= 0:
            raise ValueError("Effective N must be a positive integer")
        argv = [f"--n_gwas={value}" if value_ == MEDIAN_TOKEN else value_ for value_ in argv]
    return argv


def concatenate_weights(inputs, output):
    """Concatenate one nonempty six-column PRS-CS file per autosome, in order."""
    if len(inputs) != 22:
        raise ValueError("Exactly 22 chromosome weight files are required")
    # Validate all inputs before opening the destination, so a failed preflight
    # cannot leave a plausible-looking truncated weight set.
    for chrom, filename in enumerate(inputs, 1):
        rows = 0
        with open(filename) as handle:
            for line in handle:
                parts = line.split()
                if not parts:
                    continue
                if len(parts) != 6 or parts[0] != str(chrom):
                    raise ValueError(f"Unexpected PRS-CS row in chromosome {chrom}: {filename}")
                rows += 1
        if rows == 0:
            raise ValueError(f"Empty chromosome weight file: {filename}")
    with open(output, "w") as destination:
        for filename in inputs:
            with open(filename) as source:
                for line in source:
                    if line.strip():
                        destination.write("\t".join(line.split()) + "\n")


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def execute(config, plan):
    validation = validate_inputs(config, plan)
    existing = [path for step in plan["steps"] for path in step["outputs"] if Path(path).exists()]
    if existing:
        raise ValueError("Refusing to overwrite existing outputs; use a new output_root:\n" + "\n".join(existing))
    out = Path(config["output_root"])
    log_dir = out / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    manifest = dict(plan, validation=validation, started_utc=datetime.now(timezone.utc).isoformat(),
                    status="running", completed_steps=[], executed_commands={}, input_sha256={})
    if plan["stage"] in {"weights", "all"}:
        manifest["input_sha256"] = {trait: sha256(config["sumstats"][trait]) for trait in plan["traits"]}
    manifest_path = out / f"{plan['stage']}_manifest.json"
    try:
        for step in plan["steps"]:
            for filename in step["outputs"]:
                Path(filename).parent.mkdir(parents=True, exist_ok=True)
            if step["action"] == "concatenate_weights":
                concatenate_weights(step["inputs"], step["outputs"][0])
            else:
                argv = resolved_argv(step)
                manifest["executed_commands"][step["label"]] = argv
                env = os.environ.copy()
                env.update({"MKL_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"})
                env.update(step.get("environment", {}))
                log_path = log_dir / (step["label"].replace("/", "_") + ".log")
                print(step["label"], flush=True)
                with log_path.open("w") as log:
                    subprocess.run(argv, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
            missing = [filename for filename in step["outputs"]
                       if not Path(filename).is_file() or Path(filename).stat().st_size == 0]
            if missing:
                raise ValueError(f"Step {step['label']} did not produce expected outputs: {missing}")
            manifest["completed_steps"].append(step["label"])
            manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
        manifest["status"] = "complete"
    except Exception as error:
        manifest["status"] = "failed"
        manifest["error"] = str(error)
        raise
    finally:
        manifest["finished_utc"] = datetime.now(timezone.utc).isoformat()
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--stage", choices=("weights", "scores", "all"), default="all")
    parser.add_argument("--traits", choices=TRAITS, nargs="+", default=list(TRAITS))
    parser.add_argument("--dry-run", action="store_true", help="Print the plan without running commands or writing outputs")
    parser.add_argument("--validate", action="store_true", help="Check file/tool availability without running the pipeline")
    args = parser.parse_args(argv)
    try:
        config = load_config(args.config)
        plan = make_plan(config, args.stage, args.traits)
        if args.validate:
            plan["validation"] = validate_inputs(config, plan)
        if args.dry_run or args.validate:
            print(json.dumps(plan, indent=2))
        else:
            execute(config, plan)
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"PGI workflow error: {error}\n")


if __name__ == "__main__":
    main()
