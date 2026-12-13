"""Spearman correlations of bulk TGFB1/2/3 (Xena TPM, z within RT+) with compartment scores (RT+, n = 168)."""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import pandas as pd
from scipy.stats import spearmanr
rt = pd.read_csv("rtplus_scores_rerun_zRT.csv"); rows = []
for g in ["TGFB1", "TGFB2", "TGFB3"]:
    for o in ["CAF_abundance_harm", "CAF_abundance", "Endo_abundance_harm", "Epithelial_abundance", "CAF_response", "Endo_response"]:
        r, p = spearmanr(rt[g], rt[o]); rows.append(dict(gene=g, vs=o, rho=r, p=p, n=len(rt)))
pd.DataFrame(rows).to_csv("tgfb_ligand_bulk_correlations.csv", index=False); print(pd.DataFrame(rows).round(4).to_string())
