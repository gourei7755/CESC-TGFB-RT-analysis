"""Primary compartment response signatures derived from all three GSE208653 cancer samples (2 SCC + 1 ADC), with the squamous-only
lists as sensitivity analysis (same parameters as scripts/build_compartment_scores.py::derive_response_signatures):
  per-cell TGF-b score = obs['path_TGFB'] = scanpy.tl.score_genes(Hallmark TGF-b signaling, 54 genes, MSigDB 2023.2.Hs, use_raw=True)
  within each compartment: tertiles of path_TGFB; top tertile ('high') vs bottom tertile ('low'); Wilcoxon;
  keep logFC>0.25 & padj<0.05; first 50 by Wilcoxon score order.
Also writes the per-sample score / composition tables used for Figure 3 and the tertile split description (results/analysis/r2/)."""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import json, numpy as np, pandas as pd, scanpy as sc, gseapy as gp, anndata as an
AD = str(ROOT / "data" / "geo_screen" / "GSE208653" / "gse208653_aligned.h5ad"); OUT = str(ROOT / "results" / "analysis" / "r2") + "/"
ad = an.read_h5ad(AD)
lib = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human")
key = next(k for k in lib if "TGF" in k.upper() and "BETA" in k.upper()); hall = set(g.upper() for g in lib[key])
COMP = {"Endothelial": ["Endothelial"], "CAF": ["Fibroblast/CAF"], "Epithelial": ["Epithelial"]}
def derive(a, tag):
    out, split = {}, []
    for canon, al in COMP.items():
        sub = a[a.obs.cell_type.astype(str).isin(al)].copy(); s = sub.obs.path_TGFB.astype(float)
        q1, q2 = s.quantile([1/3, 2/3]); sub.obs["t"] = pd.cut(s, [-np.inf, q1, q2, np.inf], labels=["low", "mid", "high"])
        hl = sub[sub.obs.t.isin(["low", "high"])].copy()
        sc.tl.rank_genes_groups(hl, groupby="t", groups=["high"], reference="low", method="wilcoxon")
        de = sc.get.rank_genes_groups_df(hl, group="high"); de["names"] = de.names.astype(str).str.upper()
        sel = de[(de.logfoldchanges > 0.25) & (de.pvals_adj < 0.05)]; g = sel.names.head(50).tolist()
        out[canon] = {"response": g, "response_noTGF": [x for x in g if x not in hall], "n_cells": int(sub.n_obs),
                      "n_high": int((sub.obs.t == "high").sum()), "n_low": int((sub.obs.t == "low").sum()),
                      "q_low": float(q1), "q_high": float(q2), "n_sig_total": int(len(sel)), "n_in_signature_hallmark_genes": int(sum(x in hall for x in g))}
        for smp in sorted(sub.obs["sample"].unique()):
            m = sub.obs["sample"] == smp
            split.append(dict(set=tag, compartment=canon, sample=smp, n_cells=int(m.sum()), n_high=int(((sub.obs.t == "high") & m).sum()), n_low=int(((sub.obs.t == "low") & m).sum()), n_mid=int(((sub.obs.t == "mid") & m).sum())))
        print(tag, canon, "cells", sub.n_obs, "high/low", out[canon]["n_high"], out[canon]["n_low"], "n sig", len(g), "hallmark genes in sig", out[canon]["n_in_signature_hallmark_genes"])
    return out, split
scc, sp1 = derive(ad[ad.obs.histology == "SCC"], "SCC_only")
allc, sp2 = derive(ad, "All3")
ref = json.load(open(str(ROOT / "results/rigor/compartment_signatures.json")))["sets"]
old = json.load(open(str(ROOT / "results" / "analysis" / "sc_signatures_variants.json")))
for c in COMP:
    print(c, "SCC-only reproduces published:", scc[c]["response"] == ref[c]["response"], "| All3 identical to the SCC_plus_ADC list of scripts/sc_signatures.py:", allc[c]["response"] == old["SCC_plus_ADC"][c]["response"])
json.dump({"SCC_only": scc, "All3": allc}, open(OUT + "sc_signatures_r2.json", "w"), indent=1)
pd.DataFrame(sp1 + sp2).to_csv(OUT + "sc_tertile_split_by_sample.csv", index=False)
rows = []
for c in COMP:
    for i, g in enumerate(allc[c]["response"], 1): rows.append(dict(set="All3_primary", compartment=c, rank=i, gene=g, in_hallmark_TGFb=g in hall, in_SCC_only_signature=g in scc[c]["response"]))
    for i, g in enumerate(scc[c]["response"], 1): rows.append(dict(set="SCC_only_sensitivity", compartment=c, rank=i, gene=g, in_hallmark_TGFb=g in hall, in_SCC_only_signature=True))
pd.DataFrame(rows).to_csv(OUT + "response_signature_genes.csv", index=False)
# overlap table
ov = [dict(compartment=c, n_cells_scc_only=scc[c]["n_cells"], n_cells_all3=allc[c]["n_cells"], n_high_all3=allc[c]["n_high"], n_low_all3=allc[c]["n_low"], n_genes_scc_only=len(scc[c]["response"]), n_genes_all3=len(allc[c]["response"]),
           n_shared=len(set(scc[c]["response"]) & set(allc[c]["response"])), n_hallmark_genes_all3=allc[c]["n_in_signature_hallmark_genes"], n_all3_noTGF=len(allc[c]["response_noTGF"]), n_scc_noTGF=len(scc[c]["response_noTGF"])) for c in COMP]
pd.DataFrame(ov).to_csv(OUT + "sc_signature_overlap_r2.csv", index=False); print(pd.DataFrame(ov).to_string())
# per-sample score table + composition (Figure 3)
o = ad.obs.copy(); o["cell_type"] = o.cell_type.astype(str)
ps = o.groupby(["sample", "cell_type"], observed=True).agg(n_cells=("path_TGFB", "size"), mean_TGFB=("path_TGFB", "mean"), mean_EMT=("path_EMT", "mean")).reset_index()
tot = o.groupby("sample").size(); ps["pct_of_sample_cells"] = ps.apply(lambda r: 100 * r.n_cells / tot[r["sample"]], axis=1); ps.to_csv(OUT + "sc_per_sample_compartment.csv", index=False)
al = o.groupby("cell_type").agg(n_cells=("path_TGFB", "size"), mean_TGFB=("path_TGFB", "mean"), mean_EMT=("path_EMT", "mean")).reset_index(); al["scope"] = "all3"
sccm = o[o.histology == "SCC"].groupby("cell_type").agg(n_cells=("path_TGFB", "size"), mean_TGFB=("path_TGFB", "mean"), mean_EMT=("path_EMT", "mean")).reset_index(); sccm["scope"] = "SCC_only"
pd.concat([al, sccm]).to_csv(OUT + "sc_compartment_mean_scores.csv", index=False)
# overall stromal share (endothelial + fibroblast/CAF) per sample
st = ps[ps.cell_type.isin(["Endothelial", "Fibroblast/CAF"])].groupby("sample").agg(n_stromal=("n_cells", "sum"), pct=("pct_of_sample_cells", "sum")).reset_index(); st.to_csv(OUT + "sc_stromal_share_by_sample.csv", index=False); print(st)
print(ps.pivot(index="cell_type", columns="sample", values="mean_TGFB").round(3))
