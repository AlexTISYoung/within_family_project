"""Format meta-analysis statistics for PRS-CS and create validation.bim."""

import argparse

import pandas as pd


def format_gwas(datapath, effecttype, outpath, bimout):
    header = pd.read_csv(datapath, sep=r"\s+", nrows=0).columns
    p_column = next((name for name in (f"{effecttype}_P", f"{effecttype}_pval")
                     if name in header), None)
    if p_column is None:
        raise ValueError(f"Input requires {effecttype}_P or {effecttype}_pval")
    beta_column = f"{effecttype}_Beta"
    columns = ["SNP", "A1", "A2", beta_column, p_column, "chromosome", "pos"]
    # Read only the seven required columns, once. Keeping the complete selected
    # columns preserves the original dtype inference and output formatting.
    data = pd.read_csv(datapath, sep=r"\s+", usecols=columns)
    print(f"Observations read in: {len(data)}")

    summary = data[["SNP", "A1", "A2", beta_column, p_column]].rename(
        columns={beta_column: "BETA", p_column: "P"})
    summary = summary.drop_duplicates(subset="SNP").reset_index(drop=True)
    summary.to_csv(outpath, sep=" ", index=False)
    del summary

    # Preserve the historical BIM contract: every input row, including duplicate
    # SNP IDs, with a zero genetic-map position and no header.
    bim = data[["chromosome", "SNP", "pos", "A1", "A2"]].copy()
    bim.insert(2, "position", 0)
    bim.to_csv(bimout, sep=" ", index=False, header=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datapath", help="Path to meta-analysis output")
    parser.add_argument("--effecttype", default="dir",
                        help="Effect prefix, such as direct or population")
    parser.add_argument("--outpath", required=True, help="Formatted PRS-CS summary output")
    parser.add_argument("--bimout", required=True, help="Validation BIM output")
    args = parser.parse_args()
    print("Formatting meta analysis sumstats...")
    format_gwas(args.datapath, args.effecttype, args.outpath, args.bimout)

if __name__ == "__main__":
    main()
