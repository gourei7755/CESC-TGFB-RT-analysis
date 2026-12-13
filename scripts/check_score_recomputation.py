#!/usr/bin/env python3
"""Compare a fresh run of scripts/tcga_scores.py with the locked scores shipped in results/master_table.csv.

Usage:  python scripts/tcga_scores.py results_check/
        python scripts/check_score_recomputation.py results_check/master_table.csv

Prints the Pearson correlation of z_TGFB and z_EMT with the locked values and the RT+ univariable PFS hazard ratio per 1 SD of the TGF-beta
score for both tables. (ssGSEA ranks all genes in the input matrix, so scores depend slightly on the gene universe; see tcga_scores.py.)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

ROOT = Path(__file__).resolve().parents[1]
fresh = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results_check" / "master_table.csv")
locked = pd.read_csv(ROOT / "results" / "master_table.csv")
m = locked.merge(fresh, on="sampleId", suffixes=("_locked", "_fresh"))
print(f"samples: locked {len(locked)}, fresh {len(fresh)}, shared {len(m)}")
for c in ["z_TGFB", "z_EMT"]:
    print(f"{c}: Pearson r = {np.corrcoef(m[c + '_locked'], m[c + '_fresh'])[0, 1]:.5f}")


def rt_hr(df, col):
    d = df[(df["rt"] == "Yes") & (df["pfs_months"] > 0)][[col, "pfs_months", "pfs_event"]].dropna()
    d = d.assign(x=(d[col] - d[col].mean()) / d[col].std(ddof=0))
    s = CoxPHFitter().fit(d[["x", "pfs_months", "pfs_event"]], "pfs_months", "pfs_event").summary.loc["x"]
    return len(d), np.exp(s["coef"]), np.exp(s["coef lower 95%"]), np.exp(s["coef upper 95%"]), s["p"]


for name, df in [("locked", locked), ("fresh", fresh)]:
    n, hr, lo, hi, p = rt_hr(df, "z_TGFB")
    print(f"RT+ PFS univariable, TGF-beta score per 1 SD ({name}): n={n}, HR {hr:.2f} ({lo:.2f}-{hi:.2f}), p={p:.4f}")
