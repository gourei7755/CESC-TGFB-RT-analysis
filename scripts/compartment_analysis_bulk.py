"""Bulk TCGA-CESC compartment analyses (Figures 6, 7; Supplementary Figure S3 and Tables S1, S2) with the primary response signatures derived from all
three GSE208653 tumors (scripts/sc_response_signatures.py).
Outputs (results/analysis/r2/): r2_compartment_cox.csv, r2_score_correlations.csv, r2_distant.csv, r2_cif_distant.csv, r2_distant_counts.csv,
r2_histology_scores.csv, r2_histology_outcome.csv, r2_scores_rtplus.csv, sc_signature_overlap_r2.csv"""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import sys, json, numpy as np, pandas as pd, gseapy as gp
from scipy.stats import spearmanr, mannwhitneyu, kruskal
from lifelines import CoxPHFitter, AalenJohansenFitter
import rigor_common as rc
O = str(ROOT / "results" / "analysis" / "r2") + "/"; A = str(ROOT / "results" / "analysis") + "/"
expr = pd.read_parquet(str(ROOT / "data" / "cesc_expr_full.parquet")); expr.index = [str(g).upper() for g in expr.index]
master = pd.read_csv(str(ROOT / "results/master_table.csv")); samples = list(master.sampleId)
sig = json.load(open(O + "sc_signatures_r2.json"))
def z(s): s = pd.to_numeric(s, errors="coerce"); return (s - s.mean()) / s.std(ddof=0)
gs = {}
# SCC-only sensitivity signatures = the locked squamous-only lists in results/rigor/compartment_signatures.json
pub = json.load(open(str(ROOT / "results/rigor/compartment_signatures.json")))["sets"]
for tag, nm in [("All3", ""), ("SCC_only", "_SCConly")]:
    for c, short in [("Endothelial", "Endo"), ("CAF", "CAF"), ("Epithelial", "Epi")]:
        src = sig[tag][c] if tag == "All3" else pub[c]
        gs[f"{short}_response{nm}"] = src["response"]; gs[f"{short}_response_noTGF{nm}"] = src["response_noTGF"]
ov = [dict(compartment=c, n_cells_scc_only=sig["SCC_only"][c]["n_cells"], n_cells_all3=sig["All3"][c]["n_cells"], n_high_all3=sig["All3"][c]["n_high"], n_low_all3=sig["All3"][c]["n_low"],
           n_shared_with_scc_only=len(set(sig["All3"][c]["response"]) & set(pub[c]["response"])), n_hallmark_genes_all3=sig["All3"][c]["n_in_signature_hallmark_genes"], n_all3_noTGF=len(sig["All3"][c]["response_noTGF"]),
           n_scc_only_noTGF=len(pub[c]["response_noTGF"]), n_scc_only=len(pub[c]["response"])) for c in ["Endothelial", "CAF", "Epithelial"]]
pd.DataFrame(ov).to_csv(O + "sc_signature_overlap_r2.csv", index=False); print(pd.DataFrame(ov).to_string())
PAN = ["ACTA2","ACTG2","ADAM12","ADAM19","CNN1","COL4A1","CCN2","CTPS1","RFLNB","FSTL3","HSPB1","IGFBP3","JUNB","LAMA4","LGALS1","MAFB","MYL9","MYLK","PALLD","PCOLCE","POSTN","PPP1R12A","SEMA7A","SH3PXD2A","TAGLN","TGFBI","TNS1","TPM1"]
gs["pan_FTBRS"] = [g for g in PAN if g in expr.index]
res = gp.ssgsea(data=expr[samples], gene_sets=gs, sample_norm_method="rank", outdir=None, no_plot=True, threads=4, seed=42)
piv = res.res2d.pivot_table(index="Name", columns="Term", values="NES", aggfunc="mean").astype(float)
sc = pd.DataFrame(index=samples)
for c in piv.columns: sc[c] = z(piv[c]).reindex(sc.index)
AB = {"Endo_abundance": ["PECAM1", "VWF", "CDH5", "CLDN5", "ENG", "KDR"], "CAF_abundance": ["COL1A1", "COL1A2", "PDGFRB", "FAP"], "Epi_abundance": ["EPCAM", "KRT5", "KRT14", "KRT17", "CDH1", "SFN", "KRT19"]}
for k, g in AB.items(): sc[k] = expr.loc[g, samples].apply(z, axis=1).mean(axis=0)
for g in ["TGFB1", "TGFB2", "TGFB3"]: sc[g] = expr.loc[g, samples].astype(float)
m = rc.load_master(); rt = m[m.treatment_rt == 1].merge(sc, left_on="sampleId", right_index=True, how="left")
assert len(rt) == 168 and int(rt.pfs_event.sum()) == 48
cols = list(sc.columns)
for c in cols: rt[c] = rc.zscore(rt[c])
mv = ["stage_advanced_bin", "AGE_perSD", "histology_scc"]; rows = []
for c in cols:
    s = rt[[c, "z_TGFB"]].dropna(); rho, p = spearmanr(s[c], s.z_TGFB)
    u = rc.cox_table(rt, [c], "uni")[0]; a = rc.cox_table(rt, [c, *mv], "mv")[0]; q = rc.cox_table(rt[rt.histology_scc == 1], [c, "stage_advanced_bin", "AGE_perSD"], "scc")[0]
    rows.append(dict(score=c, n_genes=len(gs.get(c, [])) or None, rho_TGFb_score=rho, rho_p=p, n_rho=len(s), uni_hr=u["hr"], uni_lo=u["hr_low"], uni_hi=u["hr_high"], uni_p=u["p"], uni_n=u["n"], uni_ev=u["events"],
                     mv_hr=a["hr"], mv_lo=a["hr_low"], mv_hi=a["hr_high"], mv_p=a["p"], mv_n=a["n"], mv_ev=a["events"], scc_hr=q["hr"], scc_lo=q["hr_low"], scc_hi=q["hr_high"], scc_p=q["p"], scc_n=q["n"], scc_ev=q["events"]))
t = pd.DataFrame(rows); t.to_csv(O + "r2_compartment_cox.csv", index=False)
# correlations among response scores and pan-F-TBRS
cr = []
for a_, b_ in [("pan_FTBRS", "z_TGFB"), ("pan_FTBRS", "Endo_response"), ("pan_FTBRS", "CAF_response"), ("Endo_response", "Endo_abundance"), ("CAF_response", "CAF_abundance"), ("Endo_response", "CAF_response"), ("Endo_response", "Endo_response_SCConly"), ("CAF_response", "CAF_response_SCConly")]:
    s = rt[[a_, b_]].dropna(); r_, p_ = spearmanr(s[a_], s[b_]); cr.append(dict(a=a_, b=b_, rho=r_, p=p_, n=len(s)))
pd.DataFrame(cr).to_csv(O + "r2_score_correlations.csv", index=False); print(pd.DataFrame(cr))
# ---- distant progression (cause-specific; coding as in scripts/rigor_pack.py)
d0 = rt.copy(); d0["cr_event"] = np.where(d0.progression_type == "distant", 1, np.where(d0.pfs_event == 1, 2, 0))
dist = []; cif = []; cnt = []
for ex in ["z_TGFB", "Endo_response", "CAF_response"]:
    d = d0.dropna(subset=[ex, "pfs_months", "pfs_event"]).copy(); d["high"] = (d[ex] >= d[ex].median()).astype(int)
    cs = d[[ex, "stage_advanced_bin", "AGE_perSD", "histology_scc", "pfs_months"]].copy(); cs["e"] = (d.cr_event == 1).astype(int); cs = cs.dropna()
    for kind, covs in [("univariable", [ex]), ("adjusted", [ex, "stage_advanced_bin", "AGE_perSD", "histology_scc"])]:
        f = CoxPHFitter().fit(cs[covs + ["pfs_months", "e"]], "pfs_months", "e"); r = f.summary.loc[ex]
        dist.append(dict(exposure=ex, endpoint="distant (cause-specific)", model=kind, hr=r["exp(coef)"], lo=r["exp(coef) lower 95%"], hi=r["exp(coef) upper 95%"], p=r["p"], n=len(cs), events=int(cs.e.sum())))
    ua = rt.dropna(subset=[ex]); u_ = rc.cox_table(ua, [ex], "x")[0]
    dist.append(dict(exposure=ex, endpoint="any PFS event", model="univariable", hr=u_["hr"], lo=u_["hr_low"], hi=u_["hr_high"], p=u_["p"], n=u_["n"], events=u_["events"]))
    for lab, name in [(0, "Low"), (1, "High")]:
        sub = d[d.high == lab]; cnt.append(dict(exposure=ex, group=name, n=len(sub), distant=int((sub.cr_event == 1).sum()), competing=int((sub.cr_event == 2).sum())))
        if ex == "CAF_response": continue
        aj = AalenJohansenFitter(calculate_variance=True); aj.fit(sub.pfs_months, sub.cr_event, event_of_interest=1)
        ci = aj.confidence_interval_cumulative_density_; cdf = aj.cumulative_density_
        for tt, v, lo, hi in zip(cdf.index, cdf.iloc[:, 0], ci.iloc[:, 0], ci.iloc[:, 1]): cif.append(dict(exposure=ex, group=name, months=tt, cif=v, ci_low=lo, ci_high=hi))
pd.DataFrame(dist).to_csv(O + "r2_distant.csv", index=False); pd.DataFrame(cif).to_csv(O + "r2_cif_distant.csv", index=False); pd.DataFrame(cnt).to_csv(O + "r2_distant_counts.csv", index=False)
print(pd.DataFrame(dist).round(4).to_string()); print(pd.DataFrame(cnt))
# ---- histology and the TGF-beta score
m2 = m.copy(); m2["grp"] = np.where(m2.histologic_diagnosis.astype(str).str.contains("Adenosquamous", case=False), "Adenosquamous", np.where(m2.histologic_diagnosis.astype(str).str.contains("Adenocarcinoma|Endocervical Type|Endometrioid", case=False), "Adenocarcinoma", "Squamous cell"))
m2 = m2.merge(sc[["Endo_response", "CAF_response", "Endo_abundance", "CAF_abundance", "pan_FTBRS"]], left_on="sampleId", right_index=True, how="left")
hrows = []
for scope, sub in [("RT+", m2[m2.treatment_rt == 1]), ("All 281", m2)]:
    cnts = sub.grp.value_counts().to_dict()
    for var in ["z_TGFB", "Endo_response", "CAF_response", "Endo_abundance", "CAF_abundance", "pan_FTBRS"]:
        g = {k: sub.loc[sub.grp == k, var].dropna() for k in ["Squamous cell", "Adenocarcinoma", "Adenosquamous"]}
        non = sub.loc[sub.grp != "Squamous cell", var].dropna()
        p1 = mannwhitneyu(g["Adenocarcinoma"], g["Squamous cell"]).pvalue; p2 = mannwhitneyu(non, g["Squamous cell"]).pvalue
        hrows.append(dict(scope=scope, variable=var, n_scc=len(g["Squamous cell"]), n_adc=len(g["Adenocarcinoma"]), n_asc=len(g["Adenosquamous"]), n_nonscc=len(non),
                          median_scc=g["Squamous cell"].median(), median_adc=g["Adenocarcinoma"].median(), median_asc=g["Adenosquamous"].median(), median_nonscc=non.median(),
                          mean_scc=g["Squamous cell"].mean(), mean_adc=g["Adenocarcinoma"].mean(), mean_nonscc=non.mean(),
                          p_mwu_adc_vs_scc=p1, p_mwu_nonscc_vs_scc=p2))
pd.DataFrame(hrows).to_csv(O + "r2_histology_scores.csv", index=False); print(pd.DataFrame(hrows).round(4).to_string())
# histology and outcome in RT+ ; TGF-b HR in non-SCC
rtm = m2[m2.treatment_rt == 1].copy(); rtm["nonscc"] = (rtm.grp != "Squamous cell").astype(float); rtm["adc"] = (rtm.grp == "Adenocarcinoma").astype(float)
orows = []
for lab, cov, sub in [("non-SCC vs SCC, univariable", ["nonscc"], rtm), ("non-SCC vs SCC, stage+age", ["nonscc", "stage_advanced_bin", "AGE_perSD"], rtm), ("adenocarcinoma vs others, univariable", ["adc"], rtm),
                      ("TGF-b score, non-SCC subgroup, univariable", ["z_TGFB"], rtm[rtm.nonscc == 1]), ("TGF-b score, SCC subgroup (SCC only, no ASC), univariable", ["z_TGFB"], rtm[rtm.grp == "Squamous cell"]),
                      ("TGF-b score, adenocarcinoma only, univariable", ["z_TGFB"], rtm[rtm.adc == 1])]:
    try:
        r = rc.cox_table(sub, cov, lab)[0]; orows.append(dict(analysis=lab, term=cov[0], hr=r["hr"], lo=r["hr_low"], hi=r["hr_high"], p=r["p"], n=r["n"], events=r["events"]))
    except Exception as e: orows.append(dict(analysis=lab, term=cov[0], note=str(e)))
# interaction TGF-b score x non-SCC (exploratory), PFS
rtm["x"] = rtm.z_TGFB * rtm.nonscc
try:
    f = CoxPHFitter().fit(rtm[["z_TGFB", "nonscc", "x", "pfs_months", "pfs_event"]].dropna(), "pfs_months", "pfs_event"); r = f.summary.loc["x"]
    orows.append(dict(analysis="TGF-b score x non-SCC interaction (PFS, RT+)", term="x", hr=r["exp(coef)"], lo=r["exp(coef) lower 95%"], hi=r["exp(coef) upper 95%"], p=r["p"], n=len(rtm), events=int(rtm.pfs_event.sum())))
except Exception as e: orows.append(dict(analysis="interaction", note=str(e)))
orows.append(dict(analysis="events by histology (RT+): SCC / ADC / ASC", note=str({k: (int((rtm.grp == k).sum()), int(rtm.loc[rtm.grp == k, "pfs_event"].sum())) for k in ["Squamous cell", "Adenocarcinoma", "Adenosquamous"]})))
pd.DataFrame(orows).to_csv(O + "r2_histology_outcome.csv", index=False); print(pd.DataFrame(orows).round(4).to_string())
rt[["sampleId"] + cols].to_csv(O + "r2_scores_rtplus.csv", index=False)
