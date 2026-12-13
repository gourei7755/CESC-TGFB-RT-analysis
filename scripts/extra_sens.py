import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import sys, json, numpy as np, pandas as pd, gseapy as gp
from scipy.stats import spearmanr
import rigor_common as rc
expr = pd.read_parquet(str(ROOT / "data" / "cesc_expr_full.parquet")); expr.index = [str(g).upper() for g in expr.index]
master = pd.read_csv(str(ROOT / "results/master_table.csv")); samples = list(master.sampleId)
lib = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human"); key = next(k for k in lib if "TGF" in k.upper()); H = set(lib[key])
v = json.load(open("sc_signatures_variants.json"))["SCC_plus_ADC"]
gs = {"Endo_response_withADC_noTGF": [g for g in v["Endothelial"]["response"] if g not in H], "CAF_response_withADC_noTGF": [g for g in v["CAF"]["response"] if g not in H]}
res = gp.ssgsea(data=expr[samples], gene_sets=gs, sample_norm_method="rank", outdir=None, no_plot=True, threads=4, seed=42)
piv = res.res2d.pivot_table(index="Name", columns="Term", values="NES", aggfunc="mean").astype(float)
def z(s): s = pd.to_numeric(s, errors="coerce"); return (s - s.mean()) / s.std(ddof=0)
sc = pd.DataFrame(index=samples)
for c in piv.columns: sc[c] = z(piv[c]).reindex(sc.index)
for k, g in {"CAF_primary_xena": ["COL1A1", "COL1A2", "PDGFRB", "FAP"], "CAF_broad_xena": ["COL1A1", "COL1A2", "PDGFRB", "FAP", "ACTA2", "DCN", "LUM", "COL3A1", "THY1", "PDGFRA", "MMP2", "FN1"]}.items():
    sc[k] = expr.loc[g, samples].apply(z, axis=1).mean(axis=0)
m = rc.load_master(); rt = m[m.treatment_rt == 1].merge(sc, left_on="sampleId", right_index=True, how="left")
mv = ["stage_advanced_bin", "AGE_perSD", "histology_scc"]; rows = []
for c in sc.columns:
    rt[c] = rc.zscore(rt[c]); rho, p = spearmanr(rt[c], rt.z_TGFB)
    u = rc.cox_table(rt, [c], "u")[0]; a = rc.cox_table(rt, [c, *mv], "a")[0]
    rows.append(dict(score=c, n_genes=len(gs.get(c, [])) or None, rho=rho, rho_p=p, uni_hr=u["hr"], uni_lo=u["hr_low"], uni_hi=u["hr_high"], uni_p=u["p"], mv_hr=a["hr"], mv_lo=a["hr_low"], mv_hi=a["hr_high"], mv_p=a["p"], mv_n=a["n"], mv_ev=a["events"]))
t = pd.DataFrame(rows); t.to_csv("extra_sensitivity.csv", index=False); pd.set_option("display.width", 250); print(t.round(4).to_string())
