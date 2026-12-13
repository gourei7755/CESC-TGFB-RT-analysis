"""Same four CAF genes (COL1A1, COL1A2, PDGFRB, FAP) in the two expression matrices, same RT+ patients and models.
cBioPortal = CAF_core from reanalysis_tier3.load_analytic (Figure 5); Xena = CAF_abundance_harm (Section 2.6). Both z-standardized within RT+."""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import sys, importlib.util, pandas as pd
from lifelines import CoxPHFitter
from scipy.stats import spearmanr
R = str(ROOT) + "/"
spec = importlib.util.spec_from_file_location("t3", R + "scripts/reanalysis_tier3.py"); t3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(t3)
d = t3.load_analytic(); d = d[(d.PFS_time > 0) & (d.rt == "Yes")].copy()
x = pd.read_csv("bulk_compartment_scores_all294.csv")[["sampleId", "CAF_abundance_harm"]]
d = d.merge(x, on="sampleId", how="left")
z = lambda s: (s - s.mean()) / s.std(ddof=0)
d["CAF_cbio_z"] = z(d.CAF_core); d["CAF_xena_z"] = z(d.CAF_abundance_harm)
rows = []
for v in ["CAF_cbio_z", "CAF_xena_z"]:
    for lab, cov in [("univariable", []), ("model set (i): stage_adv + age", ["stage_adv", "age"])]:
        u = d[["PFS_time", "PFS_event", v, *cov]].dropna(); c = CoxPHFitter().fit(u, "PFS_time", "PFS_event"); s = c.summary.loc[v]
        rows.append(dict(score=v, model=lab, hr=s["exp(coef)"], lo=s["exp(coef) lower 95%"], hi=s["exp(coef) upper 95%"], p=s["p"], n=len(u), events=int(u.PFS_event.sum())))
r, p = spearmanr(d.CAF_cbio_z, d.CAF_xena_z, nan_policy="omit")
rows.append(dict(score="spearman cbio vs xena", model="", hr=r, p=p, n=int(d[["CAF_cbio_z", "CAF_xena_z"]].dropna().shape[0])))
t = pd.DataFrame(rows); t.to_csv("caf_matrix_compare.csv", index=False); print(t.round(4).to_string())
