"""Get the median effective N used by PRS-CS."""

import argparse
from pathlib import Path

import pandas as pd


def get_median_n(sumstats, effect):
    column = f"{effect}_N"
    data = pd.read_csv(sumstats, sep=r"\s+", usecols=[column])
    # Preserve the original all-row, missing-value-skipping median and integer
    # conversion; selecting a column does not change the effective-N definition.
    return int(data[column].median())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sumstats", required=True, help="Path to meta summary statistics")
    parser.add_argument("--effect", required=True, help="Direct or population effect prefix")
    parser.add_argument("--pheno", help="Phenotype name (retained for existing callers)")
    parser.add_argument("--outpath", required=True, help="Output directory")
    args = parser.parse_args()
    median_n = get_median_n(args.sumstats, args.effect)
    (Path(args.outpath) / f"{args.effect}_median_n.txt").write_text(str(median_n))


if __name__ == "__main__":
    main()
