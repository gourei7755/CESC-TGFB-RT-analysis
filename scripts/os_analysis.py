"""Overall survival (OS) analyses mirroring the PFS analyses. OS = cBioPortal PanCancer Atlas OS_MONTHS/OS_STATUS
(verified identical to live cBioPortal API 2026-11-11). Cohort = same 281 PFS-analytic patients (PFS>0), OS time>0."""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import sys, importlib.util, numpy as np, pandas as pd
from pathlib import Path
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
R = ROOT; OUT = ROOT / "results" / "analysis"
import rigor_common as rc
spec = importlib.util.spec_from_file_location("t3", R / "scripts/reanalysis_tier3.py"); t3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(t3)
rows = []
def cox(df, T, E, cov, label, term=None):
    u = df[[T, E, *cov]].dropna(); u = u[u[T] > 0]
    c = CoxPHFitter().fit(u, T, E); s = c.summary.loc[term or cov[0]]
    r = dict(analysis=label, term=term or cov[0], hr=s["exp(coef)"], lo=s["exp(coef) lower 95%"], hi=s["exp(coef) upper 95%"], p=s["p"], n=len(u), events=int(u[E].sum()), cindex=c.concordance_index_)
    rows.append(r); return r, c, u
# ---- A. locked scale (cohort-wide z across 294) — load_analytic path (model sets i, interaction i)
d = t3.load_analytic()
d = d[d.PFS_time > 0].copy()
d["OS_time"] = pd.to_numeric(d.os_months, errors="coerce"); d["OS_event"] = pd.to_numeric(d.os_event, errors="coerce")
print("analytic n", len(d), "OS<=0:", int((d.OS_time <= 0).sum()), "OS events", int(d.OS_event.sum()))
rt = d[d.rt == "Yes"]; rm = d[d.rt == "No"]
for lab, sub in [("RT+", rt), ("RT-", rm), ("All", d)]:
    for v in ["z_TGFB", "z_EMT"]:
        # PFS check for scale reproduction
        cox(sub, "PFS_time", "PFS_event", [v], f"CHECK PFS {lab} uni {v}")
        cox(sub, "OS_time", "OS_event", [v], f"OS {lab} uni {v}")
cox(rt, "PFS_time", "PFS_event", ["z_TGFB", "stage_adv", "age"], "CHECK PFS RT+ model (i)")
cox(rt, "OS_time", "OS_event", ["z_TGFB", "stage_adv", "age"], "OS RT+ model (i)")
cox(rt, "OS_time", "OS_event", ["z_EMT", "stage_adv", "age"], "OS RT+ model (i) z_EMT")
cox(rm, "OS_time", "OS_event", ["z_TGFB", "stage_adv", "age"], "OS RT- model (i)")
k = d[d.rt_known].copy(); k["z_TGFB_x_RT"] = k.z_TGFB * k.rt_yes
cox(k, "PFS_time", "PFS_event", ["z_TGFB", "rt_yes", "z_TGFB_x_RT", "stage_adv", "age"], "CHECK PFS interaction (i)", "z_TGFB_x_RT")
cox(k, "OS_time", "OS_event", ["z_TGFB", "rt_yes", "z_TGFB_x_RT", "stage_adv", "age"], "OS interaction (i)", "z_TGFB_x_RT")
# KM median split RT+ (locked scale, threshold = RT+ median)
med = rt.z_TGFB.median(); u = rt.dropna(subset=["OS_time", "OS_event"]); u = u[u.OS_time > 0]
hi = u.z_TGFB > med  # same rule as PFS? check below
for rule, h in [(">median", u.z_TGFB > med), (">=median", u.z_TGFB >= med)]:
    lr = logrank_test(u.OS_time[h], u.OS_time[~h], u.OS_event[h], u.OS_event[~h])
    print(rule, "n hi/lo", int(h.sum()), int((~h).sum()), "events hi/lo", int(u.OS_event[h].sum()), int(u.OS_event[~h].sum()), "logrank p", lr.p_value)
    hpfs = rt.z_TGFB > med if rule == ">median" else rt.z_TGFB >= med
    lr2 = logrank_test(rt.PFS_time[hpfs], rt.PFS_time[~hpfs], rt.PFS_event[hpfs], rt.PFS_event[~hpfs]); print("  PFS check logrank", lr2.p_value, int(rt.PFS_event[hpfs].sum()), int(rt.PFS_event[~hpfs].sum()))
print("median", med)
u = u.assign(high=(u.z_TGFB > med).astype(float)); r_ms, _, _ = cox(u, "OS_time", "OS_event", ["high"], "OS RT+ median split (high vs low)")
lr = logrank_test(u.OS_time[u.high == 1], u.OS_time[u.high == 0], u.OS_event[u.high == 1], u.OS_event[u.high == 0])
rows.append(dict(analysis="OS RT+ median split log-rank", term="high", p=lr.p_value, n=len(u), events=int(u.OS_event.sum()), n_high=int(u.high.sum()), ev_high=int(u.OS_event[u.high == 1].sum()), ev_low=int(u.OS_event[u.high == 0].sum())))
km = {}
for g, lab in [(1, "high"), (0, "low")]:
    kmf = KaplanMeierFitter().fit(u.OS_time[u.high == g], u.OS_event[u.high == g]); km[lab] = kmf
    for t in [12, 24, 36, 60]:
        rows.append(dict(analysis=f"OS RT+ KM {lab} {t}mo", term="surv", hr=float(kmf.survival_function_at_times(t).iloc[0]), lo=float(kmf.confidence_interval_survival_function_.pipe(lambda ci: ci[ci.index <= t].iloc[-1, 0])), hi=float(kmf.confidence_interval_survival_function_.pipe(lambda ci: ci[ci.index <= t].iloc[-1, 1])), n=int((u.OS_time[u.high == g] >= t).sum())))
# ---- B. model set (ii): clinical_RTpos path
c = pd.read_csv(R / "results/reanalysis/clinical_RTpos.csv")
mt = pd.read_csv(R / "results/master_table.csv")[["sampleId", "os_months", "os_event"]]
c = c.merge(mt, on="sampleId", how="left")
c2 = c.dropna(subset=["PFS_time", "PFS_event", "z_TGFB", "age"]).copy()
c2["hpv_pos"] = (c2.hpv_proxy == "HPV+").astype(float); c2["stage_cov"] = pd.to_numeric(c2.stage_advanced, errors="coerce").fillna(0.0)
c2["OS_time"] = c2.os_months; c2["OS_event"] = c2.os_event
cox(c2, "PFS_time", "PFS_event", ["z_TGFB", "stage_cov", "age", "hpv_pos"], "CHECK PFS RT+ model (ii)")
cox(c2, "OS_time", "OS_event", ["z_TGFB", "stage_cov", "age", "hpv_pos"], "OS RT+ model (ii)")
# ---- C. model set (iii): rigor path (z re-standardized within 281)
m = rc.load_master(); m["OS_time"] = pd.to_numeric(m.os_months, errors="coerce"); m["OS_event"] = pd.to_numeric(m.os_event, errors="coerce")
mv = ["stage_advanced_bin", "AGE_perSD", "histology_scc"]
rt3 = m[m.treatment_rt == 1]; rm3 = m[m.treatment_rt == 0]
cox(rt3, "pfs_months", "pfs_event", ["z_TGFB", *mv], "CHECK PFS RT+ model (iii)")
r3, c3, u3 = cox(rt3, "OS_time", "OS_event", ["z_TGFB", *mv], "OS RT+ model (iii)")
ph = proportional_hazard_test(c3, u3, time_transform="rank"); rows.append(dict(analysis="OS RT+ model (iii) Schoenfeld z_TGFB", term="z_TGFB", p=float(ph.summary.loc["z_TGFB", "p"])))
cox(rt3, "OS_time", "OS_event", ["z_TGFB"], "OS RT+ uni (rigor scale)")
cox(rm3, "OS_time", "OS_event", ["z_TGFB", *mv], "OS RT- model (iii)")
cox(rt3[rt3.histology_scc == 1], "OS_time", "OS_event", ["z_TGFB", "stage_advanced_bin", "AGE_perSD"], "OS RT+ squamous subgroup (SCC+ASC)")
k3 = m[m.treatment_rt.isin([0, 1])].copy(); k3["x"] = k3.z_TGFB * k3.treatment_rt
cox(k3, "pfs_months", "pfs_event", ["z_TGFB", "treatment_rt", "x", *mv], "CHECK PFS interaction (iii)", "x")
cox(k3, "OS_time", "OS_event", ["z_TGFB", "treatment_rt", "x", *mv], "OS interaction (iii)", "x")
out = pd.DataFrame(rows); out.to_csv(OUT / "os_results.csv", index=False)
pd.set_option("display.width", 250); print(out.to_string())
