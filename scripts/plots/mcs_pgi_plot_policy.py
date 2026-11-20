"""Shared discovery-sample filter and outcome selection for MCS PGI figures."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_METADATA = ROOT / "results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx"
METADATA_AUTHORITY = (
    "Full European-ancestry v2 discovery meta-analysis median DGE effective N "
    "among HapMap3 SNPs; Supplementary Table 4, column C, in "
    "Tan_supplementary_tables_revision_Nov_20_2026.xlsx. "
    "This is not the MCS validation sample size."
)


PHENOTYPE_CODES = {
    "Height": "height", "Depression": "depression", "BMI": "bmi", "Ever-smoker": "eversmoker",
    "Number of children": "nchildren", "Age at first birth (women)": "aafb", "Hypertension": "hypertension",
    "Eczema": "eczema", "Asthma": "asthma", "Educational Attainment": "ea", "Educational attainment": "ea", "Migraine": "migraine",
    "Non-HDL cholesterol": "nonhdl", "HDL cholesterol": "hdl", "Blood pressure (systolic)": "bps",
    "Blood pressure (diastolic)": "bpd", "Neuroticism": "neuroticism", "FEV1": "fev", "Self-rated health": "health",
    "Depressive symptoms": "depsymp", "Myopia": "nearsight", "Allergic rhinitis": "hayfever",
    "Morning person": "morningperson", "Household income": "hhincome", "Alcohol use disorder": "aud",
    "Cognitive performance": "cognition", "COPD": "copd", "Individual income": "income", "Individual Income": "income",
    "Subjective well-being": "swb", "Age-at-menarche": "agemenarche", "Age at menarche": "agemenarche", "Drinks per week": "dpw",
    "Cigarettes per day": "cpd", "ADHD": "adhd", "Cannabis": "cannabis", "Extraversion": "extraversion",
}


def filter_pgi_results(results, metadata_path=DEFAULT_METADATA, minimum_n=5000, figure_kind="ratio"):
    if figure_kind not in ("ratio", "effects", "comparison"):
        raise ValueError("figure_kind must be ratio, effects, or comparison")
    metadata_path = Path(metadata_path)
    if metadata_path.suffix.lower() == ".xlsx":
        raw = pd.read_excel(metadata_path, sheet_name="Supplementary Table 4", header=None, engine="openpyxl")
        if str(raw.iat[1, 0]).strip() != "Phenotype" or str(raw.iat[1, 2]).strip() != "Direct":
            raise ValueError("Unexpected submitted Table 4 effective-N layout")
        metadata = raw.iloc[2:, [0, 2]].copy()
        metadata.columns = ["phenotype", "n_eff_median_direct"]
        metadata["table_row"] = metadata.index + 1
        metadata["n_eff_median_direct"] = pd.to_numeric(metadata.n_eff_median_direct, errors="coerce")
        metadata = metadata.loc[metadata.n_eff_median_direct.notna()].copy()
        metadata["trait"] = metadata.phenotype.map(PHENOTYPE_CODES)
        if len(metadata) != 34 or metadata.trait.isna().any():
            raise ValueError("Expected 34 recognized phenotypes in submitted Table 4")
    else:
        metadata = pd.read_csv(metadata_path, sep="\t")
        required = {"trait", "phenotype", "n_eff_median_direct", "table_row"}
        if not required.issubset(metadata):
            raise ValueError("Effective-N manifest lacks: " + ", ".join(sorted(required-set(metadata))))
    if metadata.trait.duplicated().any():
        raise ValueError("Duplicate traits in discovery effective-N metadata")
    metadata = metadata.set_index("trait")
    pgi_codes = sorted(results.pgi_code.unique())
    missing = set(pgi_codes) - set(metadata.index)
    if missing:
        raise ValueError("Missing discovery effective N for: " + ", ".join(sorted(missing)))
    n_by_pgi = pd.to_numeric(metadata.n_eff_median_direct, errors="raise")
    if not np.isfinite(n_by_pgi.loc[pgi_codes]).all():
        raise ValueError("Nonfinite discovery effective N")
    results = results.copy()
    results["discovery_dge_effective_n"] = results.pgi_code.map(n_by_pgi)
    outcome_keep = results.pgi_code == results.validation_code
    if figure_kind in ("effects", "ratio"):
        outcome_keep |= (results.pgi_code == "ea") & results.validation_code.isin(["cognition", "cogverb"])
    selected = results.loc[(results.discovery_dge_effective_n >= minimum_n) & outcome_keep].copy()
    for pgi in pgi_codes:
        if n_by_pgi[pgi] >= minimum_n:
            rows = selected.loc[selected.pgi_code == pgi]
            outcomes = ["cognition", "cogverb", "ea"] if pgi == "ea" and figure_kind in ("effects", "ratio") else [pgi]
            expected = {(outcome, weight) for outcome in outcomes for weight in ("direct", "population")}
            if len(rows) != len(expected) or set(zip(rows.validation_code, rows.weight_type)) != expected:
                raise ValueError("Unexpected outcome/weight combinations for " + pgi)
    entries = []
    for pgi in pgi_codes:
        entries.append({
            "pgi_code": pgi,
            "discovery_phenotype": str(metadata.loc[pgi, "phenotype"]),
            "discovery_dge_effective_n": float(n_by_pgi[pgi]),
            "source_table": "Supplementary Table 4",
            "source_cell": "C" + str(int(metadata.loc[pgi, "table_row"])),
            "included": bool(n_by_pgi[pgi] >= minimum_n),
        })
    policy = {
        "metadata_source": metadata_path.name,
        "metadata_sha256": hashlib.sha256(metadata_path.read_bytes()).hexdigest(),
        "metadata_authority": METADATA_AUTHORITY,
        "minimum_discovery_dge_effective_n": minimum_n,
        "figure_kind": figure_kind,
        "outcome_policy": (
            "Same-trait validations plus all three EA outcomes: cognitive assessment, word activity, and GCSE score."
            if figure_kind in ("effects", "ratio") else
            "One same-trait validation per PGI; EA uses English and Maths GCSE score only."
        ),
        "retained_pgi_count": int(selected.pgi_code.nunique()),
        "retained_comparison_count": len(selected[["pgi_code", "validation_code"]].drop_duplicates()),
        "excluded_below_threshold": [entry for entry in entries if not entry["included"]],
        "discovery_effective_n": entries,
    }
    return selected, policy


def filter_groups(groups, results):
    keep = set(zip(results.pgi_code, results.validation_code))
    selected = []
    for label, rows in groups:
        rows = [row for row in rows if row[:2] in keep]
        if rows:
            selected.append((label, rows))
    represented = {(pgi, outcome) for _, rows in selected for pgi, outcome, _ in rows}
    if represented != keep:
        raise ValueError("Figure groups do not cover the selected phenotype/outcome pairs")
    return selected


def write_policy(output_dir, stem, policy, source_path, groups):
    output_dir = Path(output_dir)
    document = dict(policy)
    source_path = Path(source_path)
    document["results_source"] = source_path.name
    document["results_sha256"] = hashlib.sha256(source_path.read_bytes()).hexdigest()
    document["row_order"] = [
        {"pgi_code": pgi, "validation_code": outcome, "group": group.replace("\n", " ")}
        for group, rows in groups for pgi, outcome, _ in rows
    ]
    (output_dir / (stem + ".policy.json")).write_text(json.dumps(document, indent=2) + "\n")
    pd.DataFrame(policy["discovery_effective_n"]).to_csv(
        output_dir / "discovery_dge_effective_n.tsv", sep="\t", index=False)
    return document


def update_proband_effects(results, raw_root):
    """Read rerun model-based effects, including model SEs for logistic fits."""
    results = results.copy()
    for index, row in results.iterrows():
        prefix = Path(raw_root) / row.pgi_code / row.weight_type / row.validation_code / "snipar_pgs"
        for generation, estimate, se in ((1, "beta", "beta_se"), (2, "delta", "delta_se")):
            path = Path(str(prefix) + ".{}.effects.txt".format(generation))
            frame = pd.read_csv(path, sep=r"\s+", header=None, names=["term", "estimate", "se"])
            term = frame.loc[frame.term == "proband"]
            if len(term) != 1:
                raise ValueError("Expected one proband coefficient in " + str(path))
            values = term[["estimate", "se"]].to_numpy(dtype=float)[0]
            if not np.isfinite(values).all() or values[1] < 0:
                raise ValueError("Invalid proband estimate or SE in " + str(path))
            results.loc[index, estimate] = values[0]
            results.loc[index, se] = values[1]
            results.loc[index, estimate + "_source_file"] = path.name
            results.loc[index, estimate + "_source_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    return results
