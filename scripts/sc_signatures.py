"""Reproduce SCC-only response signatures (build_compartment_scores.derive_response_signatures) and derive
sensitivity signatures including the adenocarcinoma sample (ADC_6). Same fixed parameters."""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import json, numpy as np, pandas as pd, scanpy as sc, gseapy as gp, anndata as an
ad = an.read_h5ad(str(ROOT / "data" / "geo_screen" / "GSE208653" / "gse208653_aligned.h5ad"))
lib = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human")
key = next(k for k in lib if "TGF" in k.upper() and "BETA" in k.upper()); hall = set(g.upper() for g in lib[key])
COMP = {"Endothelial": ["Endothelial"], "CAF": ["Fibroblast/CAF"], "Epithelial": ["Epithelial"]}
def derive(a, tag):
    out = {}
    for canon, al in COMP.items():
        sub = a[a.obs.cell_type.astype(str).isin(al)].copy(); s = sub.obs.path_TGFB.astype(float)
        q1, q2 = s.quantile([1/3, 2/3]); sub.obs["t"] = pd.cut(s, [-np.inf, q1, q2, np.inf], labels=["low", "mid", "high"])
        hl = sub[sub.obs.t.isin(["low", "high"])].copy()
        sc.tl.rank_genes_groups(hl, groupby="t", groups=["high"], reference="low", method="wilcoxon")
        de = sc.get.rank_genes_groups_df(hl, group="high"); de["names"] = de.names.astype(str).str.upper()
        sel = de[(de.logfoldchanges > 0.25) & (de.pvals_adj < 0.05)].head(50); g = sel.names.tolist()
        out[canon] = {"response": g, "response_noTGF": [x for x in g if x not in hall], "n_cells": int(sub.n_obs)}
        print(tag, canon, "cells", sub.n_obs, "n sig", len(g))
    return out
scc = derive(ad[ad.obs.histology == "SCC"], "SCC-only")
allc = derive(ad, "SCC+ADC")
adc = derive(ad[ad.obs.histology == "ADC"], "ADC-only")
ref = json.load(open(str(ROOT / "results/rigor/compartment_signatures.json")))["sets"]
for c in COMP:
    print(c, "SCC-only reproduces published list exactly:", scc[c]["response"] == ref[c]["response"], "| overlap SCC+ADC vs published:", len(set(allc[c]["response"]) & set(ref[c]["response"])), "/50", "| ADC-only overlap:", len(set(adc[c]["response"]) & set(ref[c]["response"])))
json.dump({"SCC_only_repro": scc, "SCC_plus_ADC": allc, "ADC_only": adc}, open("sc_signatures_variants.json", "w"), indent=1)
