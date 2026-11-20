#!/usr/bin/env python
"""Estimate coherent effect moments from SNIPar text summary statistics.

The fitted basis is either (direct, paternal NTC, maternal NTC) or
(direct, average NTC). Population effects are always reconstructed as
direct + average NTC. Run with --help for input and output conventions.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


ALIASES = {
    "SNP": ["SNP", "snp", "rsid", "RSID", "ID"],
    "CHR": ["CHR", "chromosome", "CHROM", "chrom", "chr"],
    "pos": ["pos", "BP", "bp", "position", "POSITION"],
    "freq": ["freq", "f", "FRQ", "EAF", "eaf", "MAF"],
    "direct_Beta": ["direct_Beta", "theta_direct"],
    "direct_SE": ["direct_SE", "se_direct"],
    "avg_NTC_Beta": [
        "avg_NTC_Beta", "avg_parental_Beta", "theta_avgNTC", "theta_avg_NTC"
    ],
    "avg_NTC_SE": ["avg_NTC_SE", "avg_parental_SE", "se_avgNTC", "se_avg_NTC"],
    "paternal_Beta": ["paternal_Beta", "paternal_NTC_Beta", "theta_paternal"],
    "paternal_SE": ["paternal_SE", "paternal_NTC_SE", "se_paternal"],
    "maternal_Beta": ["maternal_Beta", "maternal_NTC_Beta", "theta_maternal"],
    "maternal_SE": ["maternal_SE", "maternal_NTC_SE", "se_maternal"],
    "population_Beta": ["population_Beta", "theta_population"],
    "population_SE": ["population_SE", "se_population"],
    "sib_Beta": ["sib_Beta", "sibling_Beta", "theta_sib"],
}

PAIRS = [
    ("direct", "avg_NTC"), ("direct", "population"),
    ("direct", "paternal"), ("direct", "maternal"), ("paternal", "maternal"),
]
for _left, _right in PAIRS:
    _right_aliases = (
        ["avg_NTC", "avg_parental", "avgNTC"] if _right == "avg_NTC" else [_right]
    )
    for _kind in ("r", "cov"):
        _canonical = "{}_{}_{}".format(_kind, _left, _right)
        _prefixes = ["r", "rg"] if _kind == "r" else ["cov", "sampling_cov"]
        ALIASES[_canonical] = [
            "{}_{}_{}".format(prefix, a, b)
            for prefix in _prefixes
            for right in _right_aliases
            for a, b in ((_left, right), (right, _left))
        ]

MODE_EFFECTS = {
    "parental": ["direct", "paternal", "maternal"],
    "average": ["direct", "avg_NTC"],
    "direct-population": ["direct", "population"],
}


def build_parser():
    parser = argparse.ArgumentParser(
        description=__doc__.split("Run with --help")[0].strip(),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        epilog=(
            "Supply the complete sampling covariance through effect SEs and all "
            "pairwise r_EFFECT_EFFECT columns (or cov_EFFECT_EFFECT columns). "
            "Parental mode uses average NTC=(paternal+maternal)/2. Population "
            "columns are redundant and ignored when direct and NTCs are supplied. "
            "Direct-population mode derives NTC=population-direct, transforming "
            "the full sampling covariance. No missing parental covariance is "
            "imputed. LD files must be supplied unless --ld-weight none is explicit."
        ),
    )
    parser.add_argument("sumstats", help="Text/gzip file or prefix without .sumstats.gz; @ expands to chromosomes.")
    parser.add_argument("out", help="Output prefix.")
    parser.add_argument("--chr_range", "--chr-range", nargs="+", default=None,
                        help="Chromosomes as integers/ranges, e.g. 1-22 or 1 3-5; @ defaults to available 1-22.")
    parser.add_argument("--ldscores", help="LDSC text/gzip file or prefix without .l2.ldscore.gz; @ is supported.")
    parser.add_argument("--ld-weight", choices=["inverse", "none"], default="inverse",
                        help="Use inverse LD-score weights, or explicitly disable LD weighting.")
    parser.add_argument("--mode", choices=["auto", "parental", "average", "direct-population"], default="auto",
                        help="Auto uses complete parental inputs, then average NTC, then direct/population.")
    parser.add_argument("--min_maf", "--min-maf", type=float, default=0.05,
                        help="Minimum minor allele frequency; boundary values are retained.")
    parser.add_argument("--corr_filter", "--corr-filter", type=float, default=None,
                        help="Optional maximum absolute sampling-correlation z score; disabled by default.")
    parser.add_argument("--effect-scale", "--scale", choices=["per-allele", "genotype-sd"], default="per-allele",
                        help="Genotype-sd multiplies effects by sqrt(2*f*(1-f)) and covariances by 2*f*(1-f).")
    parser.add_argument("--genotype-sd", dest="effect_scale", action="store_const", const="genotype-sd",
                        help="Alias for --effect-scale genotype-sd.")
    parser.add_argument("--n_blocks", "--n-blocks", type=int, default=200,
                        help="Number of contiguous blocks after chromosome/position sorting.")
    parser.add_argument("--block-column", help="Use supplied block labels instead of constructing contiguous blocks.")
    parser.add_argument("--duplicate-snps", choices=["error", "drop"], default="error",
                        help="Reject duplicate summary-statistic SNP IDs, or explicitly exclude every row for each duplicated ID.")
    parser.add_argument("--save_delete", "--save-delete", action="store_true",
                        help="Save metric and moment leave-one-block-out estimates.")
    parser.add_argument("--jackknife", choices=["refit", "frozen"], default="refit",
                        help="Refit optimal weights in each deletion, or freeze full-sample weights.")
    parser.add_argument("--max_iter", "--max-iter", type=int, default=100)
    parser.add_argument("--tol", type=float, default=1e-7)
    parser.add_argument("--chunk_size", "--chunk-size", type=int, default=20000)
    return parser


def parse_chromosomes(tokens):
    if tokens is None:
        return None
    values = []
    for token in tokens:
        for part in str(token).split(","):
            try:
                if "-" in part:
                    first, last = [int(value) for value in part.split("-")]
                    if first > last:
                        raise ValueError()
                    values.extend(range(first, last + 1))
                else:
                    values.append(int(part))
            except ValueError as exc:
                raise ValueError("Invalid chromosome range: " + part) from exc
    if not values or any(value < 1 for value in values):
        raise ValueError("Chromosomes must be positive integers.")
    return sorted(set(values))


def resolve_files(pattern, suffix, chromosomes=None):
    """Return (path, inferred chromosome) pairs without silently missing requests."""
    def existing_file(value):
        candidates = [Path(value), Path(value + "." + suffix)]
        if suffix.endswith(".gz"):
            candidates.append(Path(value + "." + suffix[:-3]))
        for candidate in candidates:
            if candidate.is_file():
                return candidate
        return None

    if "@" not in pattern:
        path = existing_file(pattern)
        if path is None:
            raise ValueError("Cannot find input file or prefix: " + pattern)
        inferred = chromosomes[0] if chromosomes and len(chromosomes) == 1 else None
        return [(path, inferred)]
    files = []
    for chromosome in chromosomes if chromosomes is not None else range(1, 23):
        path = existing_file(pattern.replace("@", str(chromosome)))
        if path is None:
            if chromosomes is not None:
                raise ValueError("Missing requested chromosome {} file: {}".format(chromosome, pattern))
        else:
            files.append((path, chromosome))
    if not files:
        raise ValueError("No files matched chromosome pattern: " + pattern)
    return files


def resolve_columns(columns):
    lookup = {str(name).lower(): str(name) for name in columns}
    resolved = {}
    for canonical, aliases in ALIASES.items():
        for alias in aliases:
            if alias.lower() in lookup:
                resolved[canonical] = lookup[alias.lower()]
                break
    return resolved


def missing_mode_columns(columns, mode):
    effects = MODE_EFFECTS[mode]
    missing = [effect + suffix for effect in effects for suffix in ("_Beta", "_SE")
               if effect + suffix not in columns]
    for i, left in enumerate(effects):
        for right in effects[i + 1:]:
            pair = left + "_" + right
            if "r_" + pair not in columns and "cov_" + pair not in columns:
                missing.append("r_{} (or cov_{})".format(pair, pair))
    return missing


def choose_mode(resolved_headers, requested):
    has_sibling = any("sib_Beta" in header for header in resolved_headers)
    if requested == "parental" and has_sibling:
        raise ValueError("SNIPar sibling models include the sibling term in average NTC; use --mode average.")
    modes = [requested] if requested != "auto" else ["parental", "average", "direct-population"]
    if requested == "auto" and has_sibling:
        modes.remove("parental")
    reasons = []
    for mode in modes:
        missing = sorted(set(column for header in resolved_headers
                             for column in missing_mode_columns(header, mode)))
        if not missing:
            return mode
        reasons.append("{}: {}".format(mode, ", ".join(missing)))
    raise ValueError("No complete effect vector and sampling covariance available. " + "; ".join(reasons))


def _table_header(path):
    # Tabs are meaningful field boundaries in TSVs, including missing cells.
    # General whitespace parsing would collapse those cells and shift the row.
    header = pd.read_csv(path, sep="\t", nrows=0, compression="infer")
    if len(header.columns) > 1:
        return header, "\t"
    return pd.read_csv(path, sep=r"\s+", nrows=0, compression="infer"), r"\s+"


def read_sumstats(files, mode="auto", block_column=None, enforce_chromosome=False, duplicate_snps="error"):
    tables = [_table_header(path) for path, _ in files]
    headers = [header for header, _ in tables]
    resolved_headers = [resolve_columns(header.columns) for header in headers]
    selected_mode = choose_mode(resolved_headers, mode)
    frames = []
    for (path, inferred_chromosome), (header, delimiter), resolved in zip(files, tables, resolved_headers):
        required = ["SNP", "pos", "freq"]
        if inferred_chromosome is None:
            required.append("CHR")
        missing = [name for name in required if name not in resolved]
        if missing:
            raise ValueError("{} missing required metadata: {}".format(path, ", ".join(missing)))
        if block_column and block_column not in header.columns:
            raise ValueError("{} missing block column {}".format(path, block_column))
        usecols = list(dict.fromkeys(resolved.values()))
        if block_column and block_column not in usecols:
            usecols.append(block_column)
        string_columns = {resolved[name]: str for name in ("SNP", "CHR") if name in resolved}
        if block_column:
            string_columns[block_column] = str
        frame = pd.read_csv(path, sep=delimiter, compression="infer", usecols=usecols,
                            dtype=string_columns, low_memory=False)
        blocks = frame[block_column].copy() if block_column else None
        frame = frame.rename(columns={source: canonical for canonical, source in resolved.items()})
        # Normalize covariance sources separately in each file: one chromosome may
        # supply correlations while another supplies covariances explicitly.
        effect_names = MODE_EFFECTS[selected_mode]
        for i, left in enumerate(effect_names):
            for right in effect_names[i + 1:]:
                pair = left + "_" + right
                if "cov_" + pair not in frame:
                    frame["cov_" + pair] = (_numeric(frame["r_" + pair])
                                            * _numeric(frame[left + "_SE"])
                                            * _numeric(frame[right + "_SE"]))
        if "CHR" not in frame:
            frame["CHR"] = str(inferred_chromosome)
        elif enforce_chromosome and inferred_chromosome is not None:
            actual_chromosomes = _chromosome_numbers(frame["CHR"])
            if np.any(np.isfinite(actual_chromosomes) & (actual_chromosomes != inferred_chromosome)):
                raise ValueError("{} contains CHR values inconsistent with chromosome {} in its @ pattern."
                                 .format(path, inferred_chromosome))
        if blocks is not None:
            frame["_block"] = blocks
        frames.append(frame)
    data = pd.concat(frames, ignore_index=True)
    rows_read = len(data)
    duplicated = data["SNP"].notna() & data["SNP"].duplicated(keep=False)
    if duplicated.any() and duplicate_snps == "error":
        examples = ", ".join(data.loc[duplicated, "SNP"].astype(str).unique()[:5])
        raise ValueError("Summary statistics must have unique SNP IDs; duplicates include " + examples)
    if duplicate_snps == "drop":
        excluded_ids = data.loc[duplicated, "SNP"].astype(str).unique().tolist()
        data = data.loc[~duplicated].copy()
        data.attrs["duplicate_id_qc"] = dict(rows_read=rows_read,
            excluded_rows=int(duplicated.sum()), excluded_ids=excluded_ids)
    elif duplicate_snps != "error":
        raise ValueError("duplicate_snps must be error or drop")
    return data, selected_mode


def _numeric(values):
    return pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)


def build_effect_arrays(data, mode):
    effects = MODE_EFFECTS[mode]
    betas = np.column_stack([_numeric(data[effect + "_Beta"]) for effect in effects])
    ses = np.column_stack([_numeric(data[effect + "_SE"]) for effect in effects])
    covariance = np.zeros((len(data), len(effects), len(effects)))
    covariance[:, np.arange(len(effects)), np.arange(len(effects))] = ses ** 2
    for i, left in enumerate(effects):
        for j in range(i + 1, len(effects)):
            pair = left + "_" + effects[j]
            if "cov_" + pair in data:
                values = _numeric(data["cov_" + pair])
            else:
                values = _numeric(data["r_" + pair]) * ses[:, i] * ses[:, j]
            covariance[:, i, j] = covariance[:, j, i] = values
    if mode == "direct-population":
        transform = np.array([[1.0, 0.0], [-1.0, 1.0]])
        betas = betas @ transform.T
        covariance = np.einsum("ab,nbc,dc->nad", transform, covariance, transform)
        effects = ["direct", "avg_NTC"]
    return betas, covariance, ses, effects


def _chromosome_numbers(values):
    labels = values.astype("string").str.replace(r"(?i)^chr", "", regex=True).str.upper()
    labels = labels.replace({"X": "23", "Y": "24", "XY": "25", "M": "26", "MT": "26"})
    return pd.to_numeric(labels, errors="coerce").to_numpy(dtype=float, na_value=np.nan)


def read_ldscores(files):
    frames = []
    for path, _ in files:
        header, delimiter = _table_header(path)
        lookup = {str(name).lower(): str(name) for name in header.columns}
        snp = next((lookup[name] for name in ("snp", "rsid", "id") if name in lookup), None)
        score = next((lookup[name] for name in ("l2", "ldscore", "ld_score", "ldscores") if name in lookup), None)
        if snp is None or score is None:
            raise ValueError("LD-score file {} requires SNP and L2 columns.".format(path))
        frame = pd.read_csv(path, sep=delimiter, usecols=[snp, score], dtype={snp: str},
                            compression="infer", low_memory=False).rename(columns={snp: "SNP", score: "L2"})
        frames.append(frame)
    data = pd.concat(frames, ignore_index=True)
    data = data.loc[data["SNP"].notna()].copy()
    if data["SNP"].duplicated().any():
        raise ValueError("LD-score files must have unique SNP IDs.")
    data["L2"] = _numeric(data["L2"])
    return data.set_index("SNP")["L2"]


def prepare_inputs(args):
    chromosomes = parse_chromosomes(args.chr_range)
    files = resolve_files(args.sumstats, "sumstats.gz", chromosomes)
    data, mode = read_sumstats(files, args.mode, args.block_column,
                              enforce_chromosome="@" in args.sumstats, duplicate_snps=args.duplicate_snps)
    effects, sampling, ses, names = build_effect_arrays(data, mode)
    freq = _numeric(data["freq"])
    positions = _numeric(data["pos"])
    chrom = _chromosome_numbers(data["CHR"])
    qc = {"rows_read": len(data)}
    duplicate_qc = data.attrs.get("duplicate_id_qc")
    if duplicate_qc is not None:
        qc["rows_read"] = duplicate_qc["rows_read"]
        qc["excluded_duplicate_id_rows"] = duplicate_qc["excluded_rows"]
    keep = (np.isfinite(effects).all(axis=1) & np.isfinite(sampling).all(axis=(1, 2))
            & np.isfinite(ses).all(axis=1) & np.isfinite(freq)
            & np.isfinite(positions) & np.isfinite(chrom) & data["SNP"].notna().to_numpy())
    if args.block_column:
        keep &= data["_block"].notna().to_numpy()
    qc["excluded_incomplete"] = int((~keep).sum())
    valid_metadata = (freq >= 0) & (freq <= 1) & (positions >= 0) & (chrom >= 1)
    valid_metadata &= (positions == np.floor(positions)) & (chrom == np.floor(chrom))
    if np.any(keep & ~valid_metadata):
        raise ValueError("Complete rows contain invalid frequencies, chromosomes, or positions.")
    chromosome_pass = np.isin(chrom, chromosomes) if chromosomes is not None else np.ones(len(data), dtype=bool)
    qc["excluded_chr"] = int((keep & ~chromosome_pass).sum())
    keep &= chromosome_pass
    maf_pass = np.minimum(freq, 1 - freq) >= args.min_maf
    qc["excluded_maf"] = int((keep & ~maf_pass).sum())
    keep &= maf_pass
    ldscores = None
    ld_files = []
    if args.ldscores:
        ld_files = resolve_files(args.ldscores, "l2.ldscore.gz", chromosomes)
        ldscores = data["SNP"].map(read_ldscores(ld_files)).to_numpy(dtype=float)
        ld_pass = np.isfinite(ldscores) & (ldscores > 0)
        qc["excluded_ld"] = int((keep & ~ld_pass).sum())
        keep &= ld_pass
    else:
        qc["excluded_ld"] = 0
    if not keep.any():
        raise ValueError("No SNPs remain after complete-case, MAF, and LD-score filtering.")
    if np.any((ses[keep] <= 0).any(axis=1)):
        raise ValueError("Retained SNPs must have strictly positive sampling SEs.")
    eigenvalues = np.linalg.eigvalsh(sampling[keep])
    invalid = eigenvalues[:, 0] <= 0
    if invalid.any():
        ids = data.loc[keep, "SNP"].to_numpy()[invalid][:5]
        raise ValueError(
            "{} retained SNPs have non-positive-definite sampling covariance (e.g. {}). "
            "No repair is applied; supply valid full sampling covariance and a nonredundant effect basis."
            .format(int(invalid.sum()), ", ".join(ids))
        )
    qc["excluded_corr"] = 0
    if args.corr_filter is not None:
        indices = np.flatnonzero(keep)
        cov = sampling[indices]
        diagonal = np.diagonal(cov, axis1=1, axis2=2)
        corr_pass = np.ones(len(indices), dtype=bool)
        for i in range(cov.shape[1]):
            for j in range(i + 1, cov.shape[1]):
                correlation = cov[:, i, j] / np.sqrt(diagonal[:, i] * diagonal[:, j])
                sd = correlation.std()
                # Numerical roundoff in a constant correlation must not delete every SNP.
                if sd > 32 * np.finfo(float).eps * max(1.0, np.max(np.abs(correlation))):
                    corr_pass &= np.abs(correlation - correlation.mean()) <= args.corr_filter * sd
        qc["excluded_corr"] = int((~corr_pass).sum())
        keep[indices[~corr_pass]] = False
    indices = np.flatnonzero(keep)
    indices = indices[np.lexsort((data["SNP"].astype(str).to_numpy()[indices], positions[indices], chrom[indices]))]
    if len(indices) < 3:
        raise ValueError("At least three complete SNPs are required after filtering.")
    effects, sampling = effects[indices], sampling[indices]
    if args.effect_scale == "genotype-sd":
        heterozygosity = 2 * freq[indices] * (1 - freq[indices])
        if np.any(heterozygosity <= 0):
            raise ValueError("Genotype-sd scaling requires allele frequencies strictly between zero and one.")
        effects = effects * np.sqrt(heterozygosity)[:, None]
        sampling = sampling * heterozygosity[:, None, None]
    qc["rows_retained"] = len(indices)
    metadata = {
        "mode": mode, "effect_scale": args.effect_scale, "ld_weight": args.ld_weight,
        "sumstats_files": [str(path) for path, _ in files],
        "ldscore_files": [str(path) for path, _ in ld_files], "qc": qc,
        "min_maf": args.min_maf, "corr_filter": args.corr_filter,
        "block_column": args.block_column,
        "duplicate_snps": args.duplicate_snps,
        "excluded_duplicate_snp_ids": duplicate_qc["excluded_ids"] if duplicate_qc is not None else [],
        "population_definition": "direct + average NTC",
        "average_ntc_definition": "(paternal + maternal) / 2" if mode == "parental" else
                                  "population - direct" if mode == "direct-population" else "input average NTC",
    }
    blocks = data["_block"].to_numpy()[indices] if args.block_column else None
    return effects, sampling, ldscores[indices] if ldscores is not None else None, blocks, names, metadata


def _json_safe(value):
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [_json_safe(item) for item in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def write_outputs(result, prefix, metadata, save_delete=False):
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"correlation": result["metric_names"], "est": result["estimates"], "SE": result["se"]}).to_csv(
        prefix + "_corrs.txt", sep="\t", index=False, na_rep="NA")
    pd.DataFrame({"moment": result["moment_names"], "est": result["moments"], "SE": result["moment_se"]}).to_csv(
        prefix + "_moments.tsv", sep="\t", index=False, na_rep="NA")
    for suffix, values, names in [
        ("_covariance.tsv", result["expanded_covariance"], result["expanded_names"]),
        ("_basis_covariance.tsv", result["covariance"], result["effect_names"]),
        ("_moment_sampling_covariance.tsv", result["moment_covariance"], result["moment_names"]),
    ]:
        pd.DataFrame(values, index=names, columns=names).to_csv(prefix + suffix, sep="\t", index_label="effect", na_rep="NA")
    if "metric_covariance" in result:
        pd.DataFrame(result["metric_covariance"], index=result["metric_names"], columns=result["metric_names"]).to_csv(
            prefix + "_metric_sampling_covariance.tsv", sep="\t", index_label="metric", na_rep="NA")
    if "common_weight_moments" in result:
        pd.DataFrame({"moment": result["moment_names"], "est": result["common_weight_moments"],
                      "SE": result["common_weight_moment_se"]}).to_csv(
            prefix + "_common_weight_moments.tsv", sep="\t", index=False, na_rep="NA")
        pd.DataFrame(result["common_weight_covariance"], index=result["effect_names"],
                     columns=result["effect_names"]).to_csv(
            prefix + "_common_weight_covariance.tsv", sep="\t", index_label="effect", na_rep="NA")
        pd.DataFrame(result["common_weight_moment_covariance"], index=result["moment_names"],
                     columns=result["moment_names"]).to_csv(
            prefix + "_common_weight_moment_sampling_covariance.tsv", sep="\t", index_label="moment", na_rep="NA")
    diagnostics = dict(result["diagnostics"])
    diagnostics["input"] = metadata
    with open(prefix + "_diagnostics.json", "w", encoding="utf-8") as handle:
        json.dump(_json_safe(diagnostics), handle, indent=2, allow_nan=False)
        handle.write("\n")
    if save_delete:
        pd.DataFrame(result["delete_values"], columns=result["metric_names"]).to_csv(
            prefix + "_delete.txt", sep="\t", index=False, na_rep="NA")
        pd.DataFrame(result["moment_delete"], columns=result["moment_names"]).to_csv(
            prefix + "_moment_delete.tsv", sep="\t", index=False, na_rep="NA")
        if "common_weight_moment_delete" in result:
            pd.DataFrame(result["common_weight_moment_delete"], columns=result["moment_names"]).to_csv(
                prefix + "_common_weight_moment_delete.tsv", sep="\t", index=False, na_rep="NA")


def main(argv=None):
    parser = build_parser()
    args = argv if isinstance(argv, argparse.Namespace) else parser.parse_args(argv)
    if args.ld_weight == "inverse" and args.ldscores is None:
        parser.error("provide --ldscores or explicitly choose --ld-weight none")
    if args.ld_weight == "none" and args.ldscores is not None:
        parser.error("--ldscores and --ld-weight none are mutually exclusive")
    if not np.isfinite(args.min_maf) or not 0 <= args.min_maf <= 0.5:
        parser.error("--min_maf must be between 0 and 0.5")
    if args.corr_filter is not None and (not np.isfinite(args.corr_filter) or args.corr_filter <= 0):
        parser.error("--corr_filter must be finite and positive")
    if args.n_blocks < 2 or args.max_iter < 1 or args.chunk_size < 1 or not np.isfinite(args.tol) or args.tol <= 0:
        parser.error("require n_blocks >= 2, max_iter >= 1, chunk_size >= 1, and finite tol > 0")
    # Keep --help usable without importing the estimator or SciPy.
    if __package__:
        from .estimator import fit_coherent
    else:
        from estimator import fit_coherent
    try:
        effects, sampling, ldscores, blocks, names, metadata = prepare_inputs(args)
        print("Using {} SNPs in {} mode ({} effects).".format(len(effects), metadata["mode"], args.effect_scale), flush=True)
        if metadata["mode"] in ("parental", "average"):
            print("Population = direct + average NTC; supplied population columns are ignored.", flush=True)
        print("QC: " + json.dumps(metadata["qc"], sort_keys=True), flush=True)
        result = fit_coherent(effects, sampling, ldscores=ldscores, n_blocks=args.n_blocks,
                              blocks=blocks, effect_names=names, max_iter=args.max_iter,
                              tol=args.tol, chunk_size=args.chunk_size, jackknife=args.jackknife)
        for warning in result["diagnostics"].get("warnings", []):
            print("WARNING: " + str(warning), flush=True)
        write_outputs(result, args.out, metadata, args.save_delete)
        print("Saved estimates and standard errors to " + args.out + "_corrs.txt", flush=True)
        return result
    except (ValueError, OSError, RuntimeError, np.linalg.LinAlgError) as exc:
        parser.exit(2, "error: {}\n".format(exc))


if __name__ == "__main__":
    main()
