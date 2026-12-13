"""Rebuild the aligned GSE208653 AnnData used by the compartment-signature scripts.

Reads the three 10x matrices (data/geo_screen/GSE208653/), keeps the cells that passed QC in scripts/run_gse208653_scrna.py,
attaches leiden / cell_type / path_TGFB / path_EMT from results/refinement/gse208653_cell_obs.csv, normalizes (1e4 counts, log1p) and writes
data/geo_screen/GSE208653/gse208653_aligned.h5ad.
"""
import os, sys
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc
ROOT = Path(__file__).resolve().parents[1]
SC = ROOT / "data" / "geo_screen" / "GSE208653"; OBS = str(ROOT / "results" / "refinement" / "gse208653_cell_obs.csv")
S = {"GSM6360686_SCC_4.": "SCC_4", "GSM6360687_SCC_5.": "SCC_5", "GSM6360688_ADC_6.": "ADC_6"}
ads = []
for pre, lab in S.items():
    a = sc.read_10x_mtx(SC, var_names="gene_symbols", prefix=pre, cache=False); a.var_names_make_unique()
    a.obs["sample"] = lab; a.obs["histology"] = "SCC" if lab.startswith("SCC") else "ADC"; ads.append(a)
ad = sc.concat(ads, join="outer", label="batch", index_unique="-"); ad.obs_names_make_unique()
print("before align", ad.shape)
obs = pd.read_csv(OBS); obs = obs.rename(columns={obs.columns[0]: "barcode"}).set_index("barcode")
common = ad.obs_names.intersection(obs.index); print("aligned", len(common), "of", len(obs))
ad = ad[common].copy()
for c in ["leiden", "cell_type", "path_TGFB", "path_EMT"]:
    if c in obs.columns: ad.obs[c] = obs.loc[common, c].values
assert (obs.loc[common, "sample"].values == ad.obs["sample"].values).all()
print(ad.obs.cell_type.value_counts()); print(ad.obs.histology.value_counts())
ad.layers["counts"] = ad.X.copy(); sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
ad.write_h5ad(SC / "gse208653_aligned.h5ad"); print("wrote", ad.shape)
