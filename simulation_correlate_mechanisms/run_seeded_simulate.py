#!/usr/bin/env python
"""Run SNIPar's simulate.py with a recorded random seed."""

from __future__ import annotations

import argparse
import importlib.util
import os
from pathlib import Path
import sys

import h5py
import numpy as np
from numba import njit, set_num_threads


ANALYSIS_DIR = Path(__file__).resolve().parent
PROJECT_DIR = ANALYSIS_DIR.parent
SNIPAR_DIR = PROJECT_DIR / "tools" / "snipar_latest"
SIMULATE_SCRIPT = SNIPAR_DIR / "snipar" / "scripts" / "simulate.py"

sys.path.insert(0, str(SNIPAR_DIR))


@njit
def seed_numba(seed: int) -> None:
    np.random.seed(seed)


def load_simulate_module():
    spec = importlib.util.spec_from_file_location("snipar_seeded_simulate", SIMULATE_SCRIPT)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load {SIMULATE_SCRIPT}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def add_hdf5_pedigree_header(path: Path) -> None:
    """Correct the headerless pedigree emitted by the simulation CLI."""
    if not path.exists():
        return
    with h5py.File(path, "r+") as handle:
        pedigree = np.asarray(handle["pedigree"])
        first_value = pedigree[0, 0].decode() if isinstance(pedigree[0, 0], bytes) else str(pedigree[0, 0])
        if first_value == "FID":
            return
        header = np.asarray(
            [["FID", "IID", "FATHER_ID", "MOTHER_ID", "FATHER_OBS", "MOTHER_OBS"]],
            dtype="S30",
        )
        pedigree = np.vstack((header, pedigree.astype("S30")))
        del handle["pedigree"]
        handle.create_dataset("pedigree", data=pedigree)


def main() -> None:
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--threads", type=int, default=4)
    wrapper_args, simulate_argv = parser.parse_known_args()

    os.environ["NUMBA_NUM_THREADS"] = str(wrapper_args.threads)
    set_num_threads(wrapper_args.threads)
    np.random.seed(wrapper_args.seed)
    seed_numba(wrapper_args.seed)

    module = load_simulate_module()
    simulate_args = module.parser.parse_args(simulate_argv)
    module.main(simulate_args)

    if simulate_args.impute:
        add_hdf5_pedigree_header(Path(f"{simulate_args.outprefix}phased_impute_chr_1.hdf5"))
    if simulate_args.unphased_impute:
        add_hdf5_pedigree_header(Path(f"{simulate_args.outprefix}unphased_impute_chr_1.hdf5"))


if __name__ == "__main__":
    main()
