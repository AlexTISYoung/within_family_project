#!/usr/bin/env python3

# Resolve external paths from the shared WF_* configuration.
import sys as _wf_sys
from pathlib import Path as _WfPath
_wf_sys.path.insert(0, str(_WfPath(__file__).resolve().parents[2]))
from config.paths import project_path


import pandas as pd
import shutil
import glob
import argparse

def convert_to_chrposid(path, out, copy_l2M = True):
    _WfPath(out).mkdir(parents=True, exist_ok=True)

    if copy_l2M:
        files = glob.glob(f"{path}/*.l2.M*")
        for file in files:
            print(f"Copying {file}")
            shutil.copyfile(file, f"{out}/{file.split('/')[-1]}")

    for chr in range(1,23):
        ldsc = pd.read_csv(f"{path}/{chr}.l2.ldscore.gz", sep="\t")
        ldsc["SNP"] = ldsc["CHR"].astype(str) + ":" + ldsc["BP"].astype(str)
        ldsc.to_csv(f"{out}/{chr}.l2.ldscore.gz", sep="\t", index=False, compression="gzip")

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Convert chromosome LD-score SNP identifiers to CHR:BP.')
    parser.add_argument('input_directory', help='Directory containing 1..22.l2.ldscore.gz and optional .l2.M files')
    parser.add_argument('output_directory')
    parser.add_argument('--no-copy-m', action='store_true')
    args = parser.parse_args()
    convert_to_chrposid(project_path(args.input_directory), project_path(args.output_directory), not args.no_copy_m)
