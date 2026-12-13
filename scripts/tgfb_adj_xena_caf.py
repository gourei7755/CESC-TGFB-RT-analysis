"""Sensitivity: z_TGFB HR in model set (i) (stage_adv + age, RT+) before/after adding a CAF score; cBioPortal CAF_core (Figure 5C) vs Xena-TPM 4-gene CAF abundance (same genes)."""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import importlib.util, pandas as pd
from lifelines import CoxPHFitter
R = str(ROOT) + "/"
spec = importlib.util.spec_from_file_location("t3", R + "scripts/reanalysis_tier3.py"); t3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(t3)
d = t3.load_analytic(); d = d[(d.PFS_time > 0) & (d.rt == "Yes")].merge(pd.read_csv("bulk_compartment_scores_all294.csv")[["sampleId", "CAF_abundance_harm"]], on="sampleId", how="left")
d["CAF_xena_z"] = (d.CAF_abundance_harm - d.CAF_abundance_harm.mean()) / d.CAF_abundance_harm.std(ddof=0)
rows = []
for lab, cov in [("stage_adv + age", ["stage_adv", "age"]), ("stage_adv + age + CAF_core (cBioPortal)", ["stage_adv", "age", "CAF_core"]), ("stage_adv + age + CAF_xena_z", ["stage_adv", "age", "CAF_xena_z"])]:
    u = d[["PFS_time", "PFS_event", "z_TGFB", *cov]].dropna(); s = CoxPHFitter().fit(u, "PFS_time", "PFS_event").summary
    for term in ["z_TGFB"] + [c for c in cov if c.startswith("CAF")]:
        rows.append(dict(model=lab, sample_ids_sha1=__import__("hashlib").sha1(",".join(sorted(d.loc[u.index, "sampleId"])).encode()).hexdigest()[:12], term=term, hr=s.loc[term, "exp(coef)"], lo=s.loc[term, "exp(coef) lower 95%"], hi=s.loc[term, "exp(coef) upper 95%"], p=s.loc[term, "p"], n=len(u), events=int(u.PFS_event.sum())))
t = pd.DataFrame(rows); t.to_csv("tgfb_adj_xena_caf.csv", index=False); print(t.round(4).to_string())
