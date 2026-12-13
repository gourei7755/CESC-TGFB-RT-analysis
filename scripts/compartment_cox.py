import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
import rigor_common as rc
expr = pd.read_parquet(str(ROOT / "data" / "cesc_expr_full.parquet")); expr.index = [str(g).upper() for g in expr.index]
sc = pd.read_csv("bulk_compartment_scores_all294.csv").set_index("sampleId")
for g in ["TGFB1", "TGFB2", "TGFB3"]: sc[g] = expr.loc[g, sc.index].astype(float)
m = rc.load_master(); rt = m[m.treatment_rt == 1].copy()
rt = rt.merge(sc, left_on="sampleId", right_index=True, how="left")
cols = [c for c in sc.columns]
for c in cols: rt[c] = rc.zscore(rt[c])   # z within RT+ (as load_compart)
mv = ["stage_advanced_bin", "AGE_perSD", "histology_scc"]
rows = []
for c in cols:
    s = rt[[c, "z_TGFB"]].dropna(); rho, p = spearmanr(s[c], s.z_TGFB)
    u = rc.cox_table(rt, [c], "uni")[0]; a = rc.cox_table(rt, [c, *mv], "mv")[0]
    q = rc.cox_table(rt[rt.histology_scc == 1], [c, "stage_advanced_bin", "AGE_perSD"], "scc")[0]
    rows.append(dict(score=c, rho_zTGFB=rho, rho_p=p, n_rho=len(s), uni_hr=u["hr"], uni_lo=u["hr_low"], uni_hi=u["hr_high"], uni_p=u["p"], uni_n=u["n"], uni_ev=u["events"],
                     mv_hr=a["hr"], mv_lo=a["hr_low"], mv_hi=a["hr_high"], mv_p=a["p"], mv_n=a["n"], mv_ev=a["events"],
                     scc_hr=q["hr"], scc_lo=q["hr_low"], scc_hi=q["hr_high"], scc_p=q["p"], scc_n=q["n"], scc_ev=q["events"]))
t = pd.DataFrame(rows); t.to_csv("compartment_cox_rerun.csv", index=False)
pd.set_option("display.width", 300); print(t.round(4).to_string())
# reproduction check against published task4 values
ref = pd.read_csv(str(ROOT / "results/rigor/task4_cox_summary.csv"))
for name, col in [("Endo_abundance", "Endo_abundance"), ("CAF_abundance", "CAF_abundance"), ("Endo_response", "Endo_response"), ("CAF_response", "CAF_response")]:
    r = ref[(ref.model.str.contains("multivariable") ) & (ref.term == col)]
    print(col, "published MV", r.hr.values, "rerun", t.set_index("score").loc[col, "mv_hr"])
print("corr Endo_abundance old vs harmonized (RT+):", spearmanr(rt.Endo_abundance, rt.Endo_abundance_harm))
print("corr CAF_abundance old vs harmonized (RT+):", spearmanr(rt.CAF_abundance, rt.CAF_abundance_harm))
cr = [dict(pair=f"{a} vs {b}", rho=spearmanr(rt[a], rt[b])[0], p=spearmanr(rt[a], rt[b])[1], n=len(rt)) for a, b in [("Endo_abundance", "Endo_abundance_harm"), ("CAF_abundance", "CAF_abundance_harm")]]
pd.DataFrame(cr).to_csv("abundance_old_vs_harmonized_corr.csv", index=False)
# Spearman TGFB ligands with z_TGFB, CAF_abundance, Endo_abundance_harm
for g in ["TGFB1", "TGFB2", "TGFB3"]:
    for o in ["CAF_abundance", "CAF_abundance_harm", "Endo_abundance_harm", "Epithelial_abundance"]:
        r_, p_ = spearmanr(rt[g], rt[o]); print(g, "vs", o, round(r_, 3), p_)
rt[["sampleId"] + cols].to_csv("rtplus_scores_rerun_zRT.csv", index=False)
