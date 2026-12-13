import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import json, numpy as np, pandas as pd, gseapy as gp
R = str(ROOT) + "/"
expr = pd.read_parquet(str(ROOT / "data" / "cesc_expr_full.parquet")); expr.index = [str(g).upper() for g in expr.index]
master = pd.read_csv(R + "results/master_table.csv"); samples = [s for s in master.sampleId if s in expr.columns]; print("samples", len(samples))
def z(s): s = pd.to_numeric(s, errors="coerce"); return (s - s.mean()) / s.std(ddof=0)
AB = {"Endo_abundance": ["PECAM1", "VWF", "CDH5", "CLDN5", "FLT1", "KDR", "ENG", "EGFL7"],
      "Endo_abundance_harm": ["PECAM1", "VWF", "CDH5", "CLDN5", "ENG", "KDR"],
      "CAF_abundance": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "FAP", "THY1"],
      "CAF_abundance_harm": ["COL1A1", "COL1A2", "PDGFRB", "FAP"],
      "Epithelial_abundance": ["EPCAM", "KRT5", "KRT14", "KRT17", "CDH1", "SFN", "KRT19"]}
out = pd.DataFrame(index=samples)
for k, g in AB.items(): out[k] = expr.loc[g, samples].apply(z, axis=1).mean(axis=0)
pub = json.load(open(R + "results/rigor/compartment_signatures.json"))["sets"]
var = json.load(open("sc_signatures_variants.json"))
gs = {"Endo_response": pub["Endothelial"]["response"], "Endo_response_noTGF": pub["Endothelial"]["response_noTGF"],
      "CAF_response": pub["CAF"]["response"], "CAF_response_noTGF": pub["CAF"]["response_noTGF"], "Epithelial_response": pub["Epithelial"]["response"],
      "Endo_response_withADC": var["SCC_plus_ADC"]["Endothelial"]["response"], "CAF_response_withADC": var["SCC_plus_ADC"]["CAF"]["response"],
      "Epithelial_response_withADC": var["SCC_plus_ADC"]["Epithelial"]["response"]}
res = gp.ssgsea(data=expr[samples], gene_sets=gs, sample_norm_method="rank", outdir=None, no_plot=True, threads=4, seed=42)
piv = res.res2d.pivot_table(index="Name", columns="Term", values="NES", aggfunc="mean").astype(float)
for c in piv.columns: out[c] = z(piv[c]).reindex(out.index)
out.index.name = "sampleId"; out.to_csv("bulk_compartment_scores_all294.csv")
# reproduction check vs published RT+ file (published values were z over 294 before RT+ subset)
p = pd.read_csv(R + "results/rtplus_compartment_scores.csv").set_index("sampleId")
for c in ["Endo_response", "CAF_response", "Epithelial_response", "Endo_abundance", "CAF_abundance", "Epithelial_abundance", "Endo_response_noTGF", "CAF_response_noTGF"]:
    a = out.loc[p.index, c]; print(c, "max abs diff", float((a - p[c]).abs().max()), "r", float(np.corrcoef(a, p[c])[0, 1]))
