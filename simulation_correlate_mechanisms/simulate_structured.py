#!/usr/bin/env python
"""Simulate two mating populations with calibrated Fst and environmental structure."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys

import numpy as np
from numba import njit, set_num_threads
from pysnptools.snpreader import Bed, SnpData


ANALYSIS_DIR = Path(__file__).resolve().parent
PROJECT_DIR = ANALYSIS_DIR.parent
SNIPAR_DIR = PROJECT_DIR / "tools" / "snipar_latest"
sys.path.insert(0, str(SNIPAR_DIR))

from snipar.simulate import simulate_freqs  # noqa: E402


@njit
def seed_numba(seed: int) -> None:
    np.random.seed(seed)


def realized_fst(p1: np.ndarray, p2: np.ndarray) -> float:
    pooled = 0.5 * (p1 + p2)
    between = 0.5 * (np.square(p1 - pooled) + np.square(p2 - pooled))
    return float(np.sum(between) / np.sum(pooled * (1.0 - pooled)))


def structured_frequencies(
    ancestral: np.ndarray,
    contrasts: np.ndarray,
    target_fst: float,
) -> tuple[np.ndarray, np.ndarray, float]:
    logits = np.log(ancestral / (1.0 - ancestral))
    low, high = 0.0, 20.0
    for _ in range(80):
        scale = 0.5 * (low + high)
        p1 = 1.0 / (1.0 + np.exp(-(logits + scale * contrasts)))
        p2 = 1.0 / (1.0 + np.exp(-(logits - scale * contrasts)))
        if realized_fst(p1, p2) < target_fst:
            low = scale
        else:
            high = scale
    scale = 0.5 * (low + high)
    p1 = 1.0 / (1.0 + np.exp(-(logits + scale * contrasts)))
    p2 = 1.0 / (1.0 + np.exp(-(logits - scale * contrasts)))
    return p1, p2, scale


def make_offspring(
    rng: np.random.Generator,
    frequencies: np.ndarray,
    n_families: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n_snps = frequencies.shape[0]
    fathers = rng.binomial(1, frequencies[None, :, None], size=(n_families, n_snps, 2)).astype(bool)
    mothers = rng.binomial(1, frequencies[None, :, None], size=(n_families, n_snps, 2)).astype(bool)
    paternal_draw = rng.integers(0, 2, size=(n_families, 2, n_snps), dtype=np.int8)
    maternal_draw = rng.integers(0, 2, size=(n_families, 2, n_snps), dtype=np.int8)

    offspring = np.empty((n_families, 2, n_snps, 2), dtype=bool)
    for sibling in range(2):
        offspring[:, sibling, :, 0] = np.take_along_axis(
            fathers, paternal_draw[:, sibling, :, None], axis=2
        )[:, :, 0]
        offspring[:, sibling, :, 1] = np.take_along_axis(
            mothers, maternal_draw[:, sibling, :, None], axis=2
        )[:, :, 0]

    ibd = np.empty((n_families, n_snps, 2), dtype=bool)
    ibd[:, :, 0] = paternal_draw[:, 0, :] == paternal_draw[:, 1, :]
    ibd[:, :, 1] = maternal_draw[:, 0, :] == maternal_draw[:, 1, :]
    return fathers, mothers, offspring, ibd


def calibrate_group_effect(
    base_phenotype: np.ndarray,
    group_indicator: np.ndarray,
    target_fraction: float,
) -> tuple[np.ndarray, float, float]:
    z = group_indicator - np.mean(group_indicator)
    var_z = np.var(z)
    var_base = np.var(base_phenotype)
    cov_base_z = np.mean((base_phenotype - np.mean(base_phenotype)) * z)
    a = (1.0 - target_fraction) * var_z
    b = -2.0 * target_fraction * cov_base_z
    c = -target_fraction * var_base
    coefficient = (-b + np.sqrt(b * b - 4.0 * a * c)) / (2.0 * a)
    component = coefficient * z
    phenotype = base_phenotype + component
    realized_fraction = float(np.var(component) / np.var(phenotype))
    return phenotype, float(coefficient), realized_fraction


def write_outputs(
    outprefix: Path,
    rng: np.random.Generator,
    p1: np.ndarray,
    p2: np.ndarray,
    fathers1: np.ndarray,
    mothers1: np.ndarray,
    fathers2: np.ndarray,
    mothers2: np.ndarray,
    offspring1: np.ndarray,
    offspring2: np.ndarray,
    h2: float,
    environmental_fraction: float,
    target_fst: float,
    frequency_scale: float,
    seed: int,
) -> None:
    outprefix.parent.mkdir(parents=True, exist_ok=True)
    n_group_families = offspring1.shape[0]
    n_families = 2 * n_group_families
    n_snps = p1.shape[0]

    offspring = np.vstack((offspring1, offspring2))
    genotypes = np.sum(offspring, axis=3, dtype=np.uint8).reshape((2 * n_families, n_snps))
    pooled_frequency = 0.5 * (p1 + p2)
    pooled_genotype_variance = (
        p1 * (1.0 - p1)
        + p2 * (1.0 - p2)
        + np.square(p2 - p1)
    )
    structural_bias_shape = 0.5 * (p2 - p1) / pooled_genotype_variance
    direct_effects = rng.normal(size=n_snps)
    genetic_component = genotypes.dot(direct_effects)
    direct_effects *= np.sqrt(h2 / np.var(genetic_component))
    genetic_component = genotypes.dot(direct_effects)
    residual = rng.normal(scale=np.sqrt(1.0 - h2), size=2 * n_families)
    base_phenotype = genetic_component + residual
    groups = np.repeat(np.asarray([0, 1]), 2 * n_group_families)
    phenotype, group_coefficient, realized_environmental_fraction = calibrate_group_effect(
        base_phenotype, groups, environmental_fraction
    )

    family_ids = []
    individual_ids = []
    father_ids = []
    mother_ids = []
    for group in (1, 2):
        for family in range(n_group_families):
            fid = f"1_p{group}_{family}"
            for sibling in range(2):
                family_ids.append(fid)
                individual_ids.append(f"{fid}_{sibling}")
                father_ids.append(f"0_p{group}_{family}_0")
                mother_ids.append(f"0_p{group}_{family}_1")
    iid = np.column_stack((family_ids, individual_ids))

    snp_ids = np.asarray([f"rs{i + 1}" for i in range(n_snps)])
    positions = np.arange(1, n_snps + 1)
    maps = positions.astype(float)
    alleles = np.column_stack((np.repeat("A1", n_snps), np.repeat("A2", n_snps)))
    bim = np.column_stack((np.repeat(1, n_snps), snp_ids, maps, positions, alleles))
    parent_family_ids = []
    parent_individual_ids = []
    for group in (1, 2):
        for family in range(n_group_families):
            parent_fid = f"0_p{group}_{family}"
            parent_family_ids.extend((parent_fid, parent_fid))
            parent_individual_ids.extend((f"{parent_fid}_0", f"{parent_fid}_1"))
    parent_iid = np.column_stack((parent_family_ids, parent_individual_ids))
    parent_genotypes1 = np.empty((2 * n_group_families, n_snps), dtype=np.uint8)
    parent_genotypes1[0::2, :] = np.sum(fathers1, axis=2, dtype=np.uint8)
    parent_genotypes1[1::2, :] = np.sum(mothers1, axis=2, dtype=np.uint8)
    parent_genotypes2 = np.empty((2 * n_group_families, n_snps), dtype=np.uint8)
    parent_genotypes2[0::2, :] = np.sum(fathers2, axis=2, dtype=np.uint8)
    parent_genotypes2[1::2, :] = np.sum(mothers2, axis=2, dtype=np.uint8)
    combined_iid = np.vstack((iid, parent_iid))
    combined_genotypes = np.vstack((genotypes, parent_genotypes1, parent_genotypes2))
    snp_data = SnpData(
        iid=combined_iid,
        sid=snp_ids,
        pos=np.column_stack((np.repeat(1, n_snps), maps, positions)),
        val=combined_genotypes,
    )
    Bed.write(
        str(outprefix) + "chr_1_combined.bed",
        snp_data,
        count_A1=True,
        _require_float32_64=False,
    )
    np.savetxt(str(outprefix) + "chr_1_combined.bim", bim, fmt="%s", delimiter="\t")

    phenotype_table = np.column_stack((family_ids, individual_ids, phenotype))
    phenotype_table = np.vstack((np.asarray(["FID", "IID", "phenotype"]), phenotype_table))
    np.savetxt(str(outprefix) + "phenotype.txt", phenotype_table, fmt="%s")

    ped = np.column_stack((family_ids, individual_ids, father_ids, mother_ids))
    ped = np.vstack((np.asarray([["FID", "IID", "FATHER_ID", "MOTHER_ID"]]), ped))
    np.savetxt(str(outprefix) + "pedigree.txt", ped, fmt="%s")

    relations = np.column_stack(
        (
            np.asarray(individual_ids[0::2]),
            np.asarray(individual_ids[1::2]),
            np.repeat(0.5, n_families),
            np.repeat("FS", n_families),
        )
    )
    relations = np.vstack((np.asarray(["ID1", "ID2", "PropIBD", "InfType"]), relations))
    np.savetxt(str(outprefix) + "last_gen_rel.seg", relations, fmt="%s", delimiter="\t")

    causal = np.column_stack((snp_ids, np.repeat("A1", n_snps), np.repeat("A2", n_snps), direct_effects))
    causal = np.vstack((np.asarray(["SNP", "A1", "A2", "direct"]), causal))
    np.savetxt(str(outprefix) + "causal_effects.txt", causal, fmt="%s")

    confounding_bias = group_coefficient * structural_bias_shape
    weighted_direct_bias_covariance = float(
        np.sum(pooled_genotype_variance * direct_effects * confounding_bias)
        / np.sum(pooled_genotype_variance)
    )
    metadata = {
        "seed": seed,
        "n_families": n_families,
        "n_offspring": 2 * n_families,
        "n_snps": n_snps,
        "base_h2": h2,
        "target_fst": target_fst,
        "realized_fst": realized_fst(p1, p2),
        "frequency_contrast_scale": frequency_scale,
        "target_environmental_variance_fraction": environmental_fraction,
        "realized_environmental_variance_fraction": realized_environmental_fraction,
        "group_environmental_mean_difference": group_coefficient,
        "pooled_frequency_min": float(np.min(pooled_frequency)),
        "pooled_frequency_max": float(np.max(pooled_frequency)),
        "phenotypic_variance": float(np.var(phenotype)),
        "direct_genetic_variance": float(np.var(genetic_component)),
        "direct_score_group_mean_difference": float(
            2.0 * np.sum((p2 - p1) * direct_effects)
        ),
        "weighted_direct_confounding_effect_covariance": weighted_direct_bias_covariance,
        "direct_confounding_effect_correlation": float(
            np.corrcoef(direct_effects, confounding_bias)[0, 1]
        ),
    }
    with open(str(outprefix) + "structure_metadata.json", "w", encoding="utf-8") as handle:
        json.dump(metadata, handle, indent=2)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("outprefix", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--nfam", type=int, default=10_000)
    parser.add_argument("--n-snps", type=int, default=1_000)
    parser.add_argument("--h2", type=float, default=0.5)
    parser.add_argument("--fst", type=float, default=0.01)
    parser.add_argument("--environmental-fraction", type=float, default=0.30)
    parser.add_argument("--min-maf", type=float, default=0.05)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    if args.nfam % 2:
        raise ValueError("--nfam must be even so the two populations are equally sized")
    os.environ["NUMBA_NUM_THREADS"] = str(args.threads)
    set_num_threads(args.threads)
    np.random.seed(args.seed)
    seed_numba(args.seed)
    rng = np.random.default_rng(args.seed)

    ancestral = simulate_freqs(args.n_snps, min_maf=args.min_maf)
    contrasts = rng.normal(size=args.n_snps)
    p1, p2, scale = structured_frequencies(ancestral, contrasts, args.fst)
    fathers1, mothers1, offspring1, _ = make_offspring(rng, p1, args.nfam // 2)
    fathers2, mothers2, offspring2, _ = make_offspring(rng, p2, args.nfam // 2)
    write_outputs(
        args.outprefix,
        rng,
        p1,
        p2,
        fathers1,
        mothers1,
        fathers2,
        mothers2,
        offspring1,
        offspring2,
        args.h2,
        args.environmental_fraction,
        args.fst,
        scale,
        args.seed,
    )


if __name__ == "__main__":
    main()
