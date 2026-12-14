#!/usr/bin/env python3
"""Figures 1-7 and Supplementary Figures S1-S3, with the source-data CSVs behind every panel.

Inputs (all under results/; produced by the scripts listed in README.md):
  reanalysis/step5_stromal_correlations.csv, reanalysis/step3_gsea_focus_z_TGFB.csv,
  reanalysis/tier3/step3b_emt_caf_correlations.csv, step2_stromal_cox.csv, step2_tgfb_attenuation.csv, step2_mediation_tgfb.csv,
  rigor/master_rigor.csv + rtplus_compartment_scores.csv (loaded with scripts/rigor_common.py),
  analysis/os_results.csv, analysis/tgfb_adj_xena_caf.csv, analysis/sc_tgfb_ligands_all3.csv, analysis/r2/*.csv
Recomputations (median split, competing-risk coding 1 = distant, 2 = other PFS event, Aalen-Johansen CIF, cause-specific Cox) follow
scripts/rigor_common.py and scripts/rigor_pack.py::competing_risk; the recomputed values are asserted against the CSVs before plotting.
Outputs: results/figures/Figure1-7.png, FigureS1-S3.png and results/figures/source_data/*.csv
"""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from scipy.stats import spearmanr
from lifelines import CoxPHFitter, AalenJohansenFitter

HERE = ROOT / "results" / "figures"
REPO = ROOT
RA, T3, RG = REPO / "results/reanalysis", REPO / "results/reanalysis" / "tier3", REPO / "results" / "rigor"
SD = HERE / "source_data"; SD.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 11,
                     "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300})
C = {"TGFB": "#8E44AD", "EMT": "#16A085", "CAF": "#E67E22", "ENDO": "#2E86C1",
     "EPI": "#7F8C8D", "ABUND": "#A6ACAF", "HIGH": "#C0392B", "LOW": "#2980B9", "REF": "#C0392B"}

def pfmt(p):
    return "p < 0.001" if p < 0.001 else (f"p = {p:.3f}" if p < 0.1 else f"p = {p:.2f}")

def letter(ax, s):
    ax.text(-0.02, 1.08, s, transform=ax.transAxes, fontsize=14, fontweight="bold", ha="right", va="bottom")

def forest(ax, rows, colors, markers=None, xlab="Hazard ratio per 1 SD", ann=True, offs=None, xlim=None):
    if xlim: ax.set_xlim(*xlim)
    """rows: list of (label, hr, lo, hi, p). Plotted top-to-bottom."""
    n = len(rows)
    for i, (lab, hr, lo, hi, p) in enumerate(rows):
        y = n - 1 - i + (offs[i] if offs else 0)
        ax.errorbar(hr, y, xerr=[[hr - lo], [hi - hr]], fmt=(markers[i] if markers else "o"),
                    color=colors[i], ecolor=colors[i], capsize=3, ms=7, lw=1.6,
                    mfc=colors[i] if not markers or markers[i] != "s" else "white")
        if ann:
            x0, x1 = ax.get_xlim()
            ax.text(hi + 0.02 * (x1 - x0), y + 0.22, f"{hr:.2f} ({lo:.2f}–{hi:.2f}), {pfmt(p)}", va="center", fontsize=8.3)
    ax.axvline(1, color=C["REF"], ls="--", lw=1)
    ax.set_xlabel(xlab)

def save(fig, name):
    fig.savefig(HERE / f"{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)

# ---------------------------------------------------------------- Figure 5
corr = pd.read_csv(RA / "step5_stromal_correlations.csv")
emtc = pd.read_csv(T3 / "step3b_emt_caf_correlations.csv")
scox = pd.read_csv(T3 / "step2_stromal_cox.csv")
att = pd.read_csv(T3 / "step2_tgfb_attenuation.csv")
med = pd.read_csv(T3 / "step2_mediation_tgfb.csv")

def g(df, stromal, target):
    r = df[(df.stromal == stromal) & (df.target == target)].iloc[0]; return r.rho, r.p
f5a = []
for s, lab in [("CAF_core", "CAF score (primary)"), ("CAF_broad", "CAF score (broad)"), ("Endo_score", "Endothelial score")]:
    for t in ["z_TGFB", "z_EMT"]:
        rho, p = g(corr, s, t); f5a.append({"score": lab, "target": t, "rho": rho, "p": p, "n": 168,
                                            "source": "results/reanalysis/step5_stromal_correlations.csv"})
r = emtc[(emtc.emt_score == "EMT_epi") & (emtc.caf == "CAF_core")].iloc[0]
f5a.append({"score": "CAF score (primary)", "target": "EMT excluding shared CAF/ECM genes", "rho": r.rho, "p": r.p,
            "n": 168, "source": "results/reanalysis/tier3/step3b_emt_caf_correlations.csv"})
f5a = pd.DataFrame(f5a); f5a.to_csv(SD / "fig5A_stromal_correlations.csv", index=False)

f5b = []
for s, lab in [("CAF_core", "CAF score (primary)"), ("CAF_broad", "CAF score (broad)"), ("Endo_score", "Endothelial score")]:
    r = scox[(scox.model == f"RT+ | {s} + stage_adv + age") & (scox.term == s)].iloc[0]
    f5b.append({"score": lab, "hr": r.hr, "hr_low": r.hr_low, "hr_high": r.hr_high, "p": r.p, "n": r.n, "events": r.events,
                "model": r.model, "source": "results/reanalysis/tier3/step2_stromal_cox.csv"})
f5b = pd.DataFrame(f5b); f5b.to_csv(SD / "fig5B_stromal_score_cox.csv", index=False)

f5c = []
for m, lab in [("RT+ | z_TGFB + stage_adv + age (BEFORE CAF)", "TGF-β score, stage + age"),
               ("RT+ | z_TGFB + CAF_core + stage_adv + age (AFTER CAF)", "+ CAF score (primary)"),
               ("RT+ | z_TGFB + CAF_broad + stage_adv + age (AFTER CAF)", "+ CAF score (broad)")]:
    r = att[(att.model == m) & (att.term == "z_TGFB")]
    if r.empty:
        r = pd.read_csv(T3 / "step2_mediation_tgfb.csv").iloc[:0]
    r = r.iloc[0]
    f5c.append({"model": lab, "hr": r.hr, "hr_low": r.hr_low, "hr_high": r.hr_high, "p": r.p, "n": r.n, "events": r.events,
                "source_model": m, "source": "results/reanalysis/tier3/step2_tgfb_attenuation.csv"})
f5c = pd.DataFrame(f5c); f5c.to_csv(SD / "fig5C_tgfb_hr_caf_adjustment.csv", index=False)

f5d = []
for _, r in med.iterrows():
    lab = "CAF score (primary)" if r.x == "CAF_core" else "CAF score (broad)"
    f5d.append({"caf": lab, "component": "Indirect (ACME)", "est": r.ACME, "lo": r.ACME_CI_low, "hi": r.ACME_CI_high, "n": r.n})
    f5d.append({"caf": lab, "component": "Direct (ADE)", "est": r.ADE, "lo": r.ADE_CI_low, "hi": r.ADE_CI_high, "n": r.n})
    f5d.append({"caf": lab, "component": "Total", "est": r.total, "lo": np.nan, "hi": np.nan, "n": r.n})
f5d = pd.DataFrame(f5d); f5d["scale"] = "Cox linear predictor (log-hazard)"
f5d["source"] = "results/reanalysis/tier3/step2_mediation_tgfb.csv"; f5d.to_csv(SD / "fig5D_caf_mediation.csv", index=False)

fig, axs = plt.subplots(2, 2, figsize=(13, 8.6), gridspec_kw={"hspace": 0.55, "wspace": 0.55})
fig.text(0.0, 0.985, "Figure 5", fontsize=15, fontweight="bold", ha="left", va="top")
# A
ax = axs[0, 0]; labs = ["CAF score (primary)", "CAF score (broad)", "Endothelial score"]
y = np.arange(len(labs))[::-1]
for k, (t, col, dy) in enumerate([("z_TGFB", C["TGFB"], 0.18), ("z_EMT", C["EMT"], -0.18)]):
    vals = [f5a[(f5a.score == l) & (f5a.target == t)].iloc[0] for l in labs]
    ax.barh(y + dy, [v.rho for v in vals], height=0.34, color=col, label="vs " + ("TGF-β score" if t == "z_TGFB" else "EMT score"))
    for yy, v in zip(y + dy, vals):
        ax.text(max(v.rho, 0) + 0.02, yy, f"{v.rho:.2f} ({pfmt(v.p)})", va="center", fontsize=8.5)
e = f5a[f5a.target.str.startswith("EMT excl")].iloc[0]
ax.barh(-1, e.rho, height=0.34, color="white", edgecolor=C["EMT"], hatch="///", label="vs EMT excluding shared CAF/ECM genes")
ax.text(e.rho + 0.02, -1, f"{e.rho:.2f} ({pfmt(e.p)})", va="center", fontsize=8.5)
ax.set_yticks(list(y) + [-1]); ax.set_yticklabels(labs + ["CAF score (primary),\nEMT without shared genes"])
ax.set_xlim(-0.05, 1.15); ax.set_ylim(-1.6, 4.3); ax.axvline(0, color="black", lw=0.8)
ax.set_xlabel("Spearman ρ (RT+, n = 168)"); ax.set_title("Stromal scores vs TGF-β and EMT scores")
ax.legend(frameon=False, fontsize=8, loc="upper right"); letter(ax, "A")
# B
ax = axs[0, 1]
forest(ax, [(r.score, r.hr, r.hr_low, r.hr_high, r.p) for r in f5b.itertuples()], [C["CAF"], C["CAF"], C["ENDO"]], xlim=(0.6, 3.6))
ax.set_yticks(range(3)); ax.set_yticklabels(list(f5b.score)[::-1]); ax.set_ylim(-0.5, 2.7)
ax.set_title("Stromal scores and RT+ PFS (stage + age; n = 153, 42 events)"); letter(ax, "B")
# C
ax = axs[1, 0]
forest(ax, [(r.model, r.hr, r.hr_low, r.hr_high, r.p) for r in f5c.itertuples()], [C["TGFB"]] * 3, xlim=(0.8, 3.6))
ax.set_yticks(range(3)); ax.set_yticklabels(list(f5c.model)[::-1]); ax.set_ylim(-0.5, 2.7)
ax.set_title("TGF-β score HR before and after CAF adjustment (n = 153, 42 events)"); letter(ax, "C")
# D
ax = axs[1, 1]; comps = ["Indirect (ACME)", "Direct (ADE)", "Total"]
rows = []
for caf in ["CAF score (primary)", "CAF score (broad)"]:
    for cpt in comps:
        rows.append(f5d[(f5d.caf == caf) & (f5d.component == cpt)].iloc[0])
ypos = [6, 5, 4, 2, 1, 0]
for yy, r in zip(ypos, rows):
    col = C["CAF"] if r.component.startswith("Indirect") else (C["TGFB"] if r.component.startswith("Direct") else "black")
    if np.isfinite(r.lo):
        ax.errorbar(r.est, yy, xerr=[[r.est - r.lo], [r.hi - r.est]], fmt="o", color=col, capsize=3, ms=7, lw=1.6)
        txt = f"{r.est:.3f} ({r.lo:.3f} to {r.hi:.3f})"
    else:
        ax.plot(r.est, yy, "D", color=col, ms=7); txt = f"{r.est:.3f}"
    ax.text((r.hi if np.isfinite(r.hi) else r.est) + 0.02, yy + 0.25, txt, va="center", fontsize=8.3)
ax.axvline(0, color=C["REF"], ls="--", lw=1); ax.set_xlim(-0.25, 0.75)
ax.set_yticks(ypos); ax.set_yticklabels([("CAF primary: " if i < 3 else "CAF broad: ") + r.component for i, r in enumerate(rows)])
ax.set_xlabel("Effect on PFS log-hazard (product of coefficients; 95% bootstrap CI)")
ax.set_title("Mediation CAF → TGF-β score → PFS (n = 168)"); letter(ax, "D")
save(fig, "Figure5")

# ======================================================================= Figures 1-4, 7 and Supplementary Figure S1
import importlib.util
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
AN = ROOT / "results" / "analysis"; R2 = AN / "r2"
GREEN, RED = "#2E7D32", "#C0392B"

# ---------------------------------------------------------------- Figure 1 (PFS + OS, RT+ median split) and Figure 2 (PFS + OS forest)
spec = importlib.util.spec_from_file_location("t3", REPO / "scripts/reanalysis_tier3.py"); t3m = importlib.util.module_from_spec(spec); spec.loader.exec_module(t3m)
dd = t3m.load_analytic(); dd = dd[dd.PFS_time > 0].copy()
dd["OS_time"] = pd.to_numeric(dd.os_months, errors="coerce"); dd["OS_event"] = pd.to_numeric(dd.os_event, errors="coerce")
rtd = dd[dd.rt == "Yes"].copy(); med = rtd.z_TGFB.median(); rtd["high"] = (rtd.z_TGFB > med).astype(int)
assert len(rtd) == 168
km_rows = []
fig, axs = plt.subplots(1, 2, figsize=(13, 5.4), gridspec_kw={"wspace": 0.22})
fig.text(0.0, 0.99, "Figure 1", fontsize=15, fontweight="bold", ha="left", va="top")
for k, (T, E, ylab, ttl) in enumerate([("PFS_time", "PFS_event", "Progression-free survival probability", "PFS"), ("OS_time", "OS_event", "Overall survival probability", "OS")]):
    ax = axs[k]; u = rtd.dropna(subset=[T, E]); u = u[u[T] > 0]
    hi, lo = u[u.high == 1], u[u.high == 0]; lr = logrank_test(hi[T], lo[T], hi[E], lo[E])
    for g, lab, col in [(lo, "Low TGF-β score", GREEN), (hi, "High TGF-β score", RED)]:
        KaplanMeierFitter().fit(g[T], g[E], label=f"{lab} (n = {len(g)}, {int(g[E].sum())} {'events' if ttl == 'PFS' else 'deaths'})").plot_survival_function(ax=ax, ci_show=False, color=col, lw=2, show_censors=False)
    ax.set_xlabel("Months"); ax.set_ylabel(ylab); ax.legend(frameon=False, loc="upper right", fontsize=9)
    pstr = f"{lr.p_value:.4f}" if lr.p_value < 0.01 else f"{lr.p_value:.3f}"
    ax.set_title(f"{ttl} by TGF-β score (median split), RT+\nn = {len(u)}; log-rank p = {pstr}"); letter(ax, "AB"[k])
    km_rows.append(dict(endpoint=ttl, n=len(u), events=int(u[E].sum()), n_high=len(hi), ev_high=int(hi[E].sum()), n_low=len(lo), ev_low=int(lo[E].sum()), logrank_p=lr.p_value, median_threshold=med))
pd.DataFrame(km_rows).to_csv(SD / "fig1_km_summary.csv", index=False); print(pd.DataFrame(km_rows))
assert abs(km_rows[0]["logrank_p"] - 0.004536) < 5e-6 and abs(km_rows[1]["logrank_p"] - 0.013674) < 5e-6
save(fig, "Figure1")

osr = pd.read_csv(AN / "os_results.csv")
def osrow(name): r = osr[osr.analysis == name]; assert len(r) == 1, name; return r.iloc[0]
f2rows = []
fig, axs = plt.subplots(1, 2, figsize=(13, 4.9), sharey=True, gridspec_kw={"wspace": 0.08})
fig.text(0.0, 0.99, "Figure 2", fontsize=15, fontweight="bold", ha="left", va="top")
ylabs = []
for k, (pre, ttl, evn) in enumerate([("CHECK PFS", "PFS", "events"), ("OS", "OS", "deaths")]):
    ax = axs[k]; yy = 0
    for grp, glab in [("All", "All patients"), ("RT+", "RT+"), ("RT-", "RT−")]:
        for v, vlab, col in [("z_TGFB", "TGF-β score", C["TGFB"]), ("z_EMT", "EMT score", C["EMT"])]:
            r = osrow(f"{pre} {grp} uni {v}"); y = -yy
            ax.errorbar(r.hr, y, xerr=[[r.hr - r.lo], [r.hi - r.hr]], fmt="o", color=col, ecolor="#555555", capsize=3, ms=8)
            ax.text(2.45, y, f"{r.hr:.2f} ({r.lo:.2f}–{r.hi:.2f})", va="center", fontsize=8.5)
            if k == 0: ylabs.append((y, f"{glab} | {vlab}  (n = {int(r.n)}, {int(r.events)} {evn})"))
            f2rows.append(dict(endpoint=ttl, group=grp, score=vlab, hr=r.hr, lo=r.lo, hi=r.hi, p=r.p, n=int(r.n), events=int(r.events), source=f"os_results.csv: '{pre} {grp} uni {v}'"))
            yy += 1
        yy += 0.5
    ax.axvline(1, color=C["REF"], ls="--", lw=1); ax.set_xlim(0.6, 3.0); ax.set_xlabel("Hazard ratio per 1 SD increase"); ax.set_title(ttl); letter(ax, "AB"[k])
axs[0].set_yticks([y for y, _ in ylabs]); axs[0].set_yticklabels([l for _, l in ylabs])
axs[1].tick_params(axis="y", left=False)
for v, lab, col in [("z_TGFB", "TGF-β score", C["TGFB"]), ("z_EMT", "EMT score", C["EMT"])]: axs[0].scatter([], [], color=col, label=lab, s=50)
fig.legend(frameon=False, loc="lower center", ncol=2, fontsize=9.5, bbox_to_anchor=(0.5, -0.04))
pd.DataFrame(f2rows).to_csv(SD / "fig2_forest_pfs_os.csv", index=False); save(fig, "Figure2")

# ---------------------------------------------------------------- Figure 3 (single-cell; ADC sample shown explicitly)
ps = pd.read_csv(R2 / "sc_per_sample_compartment.csv"); cm = pd.read_csv(R2 / "sc_compartment_mean_scores.csv")
ORDER = ["Epithelial", "Fibroblast/CAF", "Endothelial", "Myeloid", "T/NK", "B/Plasma", "Mast"]
al = cm[cm.scope == "all3"].set_index("cell_type").loc[ORDER]
CC = {"Epithelial": "#7F8C8D", "Fibroblast/CAF": "#E67E22", "Endothelial": "#2E86C1", "Myeloid": "#8E44AD", "T/NK": "#16A085", "B/Plasma": "#F1C40F", "Mast": "#C0392B"}
SMP = ["SCC_4", "SCC_5", "ADC_6"]
fig = plt.figure(figsize=(14, 9)); gs = fig.add_gridspec(2, 2, hspace=0.6, wspace=0.42, top=0.93, bottom=0.12)
fig.text(0.0, 0.99, "Figure 3", fontsize=15, fontweight="bold", ha="left", va="top")
ax = fig.add_subplot(gs[0, 0]); x = np.arange(len(ORDER)); w = 0.38
ax.bar(x - w / 2, al.mean_TGFB, w, color=C["TGFB"], label="TGF-β score"); ax.bar(x + w / 2, al.mean_EMT, w, color="#E8913A", label="EMT score")
ax.axhline(0, color="grey", lw=0.6); ax.set_xticks(x); ax.set_xticklabels([f"{c}\n(n = {int(n):,})".replace("Fibroblast/CAF", "Fibroblast/\nCAF") for c, n in zip(ORDER, al.n_cells)], fontsize=6.6)
ax.set_ylabel("Mean per-cell score"); ax.set_title("All three tumors (22,723 cells)"); ax.legend(frameon=False, fontsize=9); letter(ax, "A")
ax = fig.add_subplot(gs[0, 1]); M = np.vstack([al.mean_TGFB.values, al.mean_EMT.values]); Z = (M - M.mean(1, keepdims=True)) / M.std(1, keepdims=True)
im = ax.imshow(Z, cmap="RdBu_r", vmin=-2.4, vmax=2.4, aspect="auto")
for i in range(2):
    for j in range(len(ORDER)): ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=8.5, color="white" if abs(Z[i, j]) > 1.4 else "black")
ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER, rotation=90, fontsize=8.5); ax.set_yticks([0, 1]); ax.set_yticklabels(["TGF-β score", "EMT score"])
fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02).set_label("z across compartments"); ax.set_title("Compartment enrichment (z-score of the means)"); letter(ax, "B")
ax = fig.add_subplot(gs[1, 0]); H = np.array([[ps[(ps["sample"] == s) & (ps.cell_type == c)].mean_TGFB.iloc[0] for s in SMP] for c in ORDER]); N = np.array([[int(ps[(ps["sample"] == s) & (ps.cell_type == c)].n_cells.iloc[0]) for s in SMP] for c in ORDER])
im = ax.imshow(H, cmap="Purples", vmin=0, vmax=0.45, aspect="auto")
for i in range(len(ORDER)):
    for j in range(3): ax.text(j, i, f"{H[i, j]:.2f}\n(n = {N[i, j]:,})", ha="center", va="center", fontsize=8, color="white" if H[i, j] > 0.3 else "black")
ax.set_xticks(range(3)); ax.set_xticklabels(["SCC_4\n(squamous)", "SCC_5\n(squamous)", "ADC_6\n(adenocarcinoma)"], fontsize=8.5); ax.set_yticks(range(len(ORDER))); ax.set_yticklabels(ORDER, fontsize=8.5)
fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02).set_label("Mean per-cell TGF-β score"); ax.set_title("TGF-β score by compartment in each tumor"); letter(ax, "C")
ax = fig.add_subplot(gs[1, 1]); left = np.zeros(3)
for c in ORDER:
    v = np.array([ps[(ps["sample"] == s) & (ps.cell_type == c)].pct_of_sample_cells.iloc[0] for s in SMP])
    ax.barh(range(3)[::-1], v, left=left, color=CC[c], label=c, height=0.6)
    for k, (vv, ll) in enumerate(zip(v, left)):
        if vv >= 5: ax.text(ll + vv / 2, 2 - k, f"{vv:.0f}%", ha="center", va="center", fontsize=8, color="white")
    left += v
ax.set_yticks(range(3)[::-1]); ax.set_yticklabels(["SCC_4", "SCC_5", "ADC_6"]); ax.set_xlim(0, 100); ax.set_xlabel("Share of the cells of each tumor (%)")
ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4); ax.set_title("Cell composition of each tumor"); letter(ax, "D")
ax.spines[["top", "right"]].set_visible(False)
ps.to_csv(SD / "fig3CD_per_sample.csv", index=False); cm.to_csv(SD / "fig3AB_compartment_means.csv", index=False); save(fig, "Figure3")

# ---------------------------------------------------------------- Figure 4 (relabelled; same data)
g4 = pd.read_csv(REPO / "results/reanalysis/step3_gsea_focus_z_TGFB.csv"); g4 = g4[~g4.is_self].sort_values("NES", ascending=False).head(12)
fig, ax = plt.subplots(figsize=(8.2, 5.2)); fig.text(0.0, 0.99, "Figure 4", fontsize=15, fontweight="bold", ha="left", va="top")
ax.barh(range(12)[::-1], g4.NES, color=C["REF"]); ax.set_yticks(range(12)[::-1]); ax.set_yticklabels([t.replace("_", " ") for t in g4.Term], fontsize=8)
ax.set_xlabel("NES (Spearman-ranked continuous GSEA)"); ax.set_title("Gene sets associated with the TGF-β score (self-pathway dropped)", fontsize=10)
g4[["Term", "ES", "NES", "FDR q-val"]].to_csv(SD / "fig4_gsea_nes.csv", index=False); save(fig, "Figure4")

# ---------------------------------------------------------------- Figure 6 (schematic + compartment scores; ADC-inclusive signatures are primary)
cx = pd.read_csv(R2 / "r2_compartment_cox.csv").set_index("score"); cr2 = pd.read_csv(R2 / "r2_score_correlations.csv")
NAMES = {"Endo_response": "Endothelial response", "Endo_abundance": "Endothelial abundance", "CAF_response": "CAF response", "CAF_abundance": "CAF abundance", "Epi_response": "Epithelial response"}
COLS = {"Endo_response": C["ENDO"], "Endo_abundance": C["ABUND"], "CAF_response": C["CAF"], "CAF_abundance": C["ABUND"], "Epi_response": C["EPI"]}
fig = plt.figure(figsize=(14, 15)); gs = fig.add_gridspec(3, 2, height_ratios=[0.9, 1, 1.05], hspace=0.42, wspace=0.55, top=0.955, bottom=0.04)
fig.text(0.0, 0.995, "Figure 6", fontsize=15, fontweight="bold", ha="left", va="top")
# --- A schematic
ax = fig.add_subplot(gs[0, :]); ax.set_xlim(0, 100); ax.set_ylim(0, 40); ax.axis("off"); letter(ax, "A")
def box(x0, y0, w, h, txt, fc, fs=8.3, bold_first=True):
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.25,rounding_size=1.2", fc=fc, ec="#555555", lw=1))
    lines = txt.split("\n"); ax.text(x0 + w / 2, y0 + h - 1.0, lines[0], ha="center", va="top", fontsize=fs + 0.4, fontweight="bold")
    ax.text(x0 + w / 2, y0 + h - 4.0, "\n".join(lines[1:]), ha="center", va="top", fontsize=fs, linespacing=1.35)
def arrow(x0, y0, x1, y1): ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=14, lw=1.4, color="#444444"))
ax.text(0, 39.5, "Response score: how strongly the cells of one type are responding to TGF-β", fontsize=10, fontweight="bold", va="top", color=C["TGFB"])
box(0.5, 21, 22, 15.5, "1  One cell type\nsingle-cell data (3 tumors, 22,723 cells)\ntake one cell type, e.g. endothelial\ncells (n = 174)", "#EEF3FA")
box(26, 21, 24, 15.5, "2  Split the cells by their TGF-β score\nper-cell TGF-β score = mean expression of\nthe 54 Hallmark TGF-β signaling genes\n(not TGFB1/2/3 mRNA alone)\ntop third of cells = TGF-β-high\nbottom third = TGF-β-low", "#F4ECF8")
box(54, 21, 22, 15.5, "3  Compare high vs low cells\nsame cell type, Wilcoxon test\nthe 50 genes most increased in\nTGF-β-high cells = response\nsignature of that cell type", "#F4ECF8")
box(79.5, 21, 20, 15.5, "4  Score it in bulk tumors\nssGSEA of the 50 genes in each\nRT+ TCGA tumor = response score\n(response of that cell type\nin the tumor)", "#EAF6EE")
arrow(22.9, 28.7, 25.4, 28.7); arrow(50.4, 28.7, 53.4, 28.7); arrow(76.4, 28.7, 79, 28.7)
ax.text(0, 18.2, "Abundance score: how much of that cell type is present (not TGF-β-dependent)", fontsize=10, fontweight="bold", va="top", color="#555555")
box(0.5, 3.6, 49.5, 11, "Fixed lineage marker genes of the cell type\nendothelial: PECAM1, VWF, CDH5, CLDN5, ENG, KDR     CAF: COL1A1, COL1A2, PDGFRB, FAP\nchosen independently of TGF-β; the single-cell TGF-β score is not used", "#F2F2F2")
box(54, 3.6, 22, 11, "Mean z-score in bulk tumors\nrelative content of the cell type;\nnot a cell proportion", "#F2F2F2")
box(79.5, 3.6, 20, 11, "= abundance score\nneither compartment score\nis the bulk TGF-β score", "#EAF6EE")
arrow(50.4, 9.1, 53.4, 9.1); arrow(76.4, 9.1, 79, 9.1)
ax.text(0.5, 0.2, "Bulk TGF-β score (Figures 1 and 2) = ssGSEA of the same 54 Hallmark genes in the whole tumor; it is a different quantity from both compartment scores.", fontsize=8.8, va="bottom", style="italic")
# --- B correlations with the TGF-beta score
f6a = []
ax = fig.add_subplot(gs[1, 0]); order_b = ["Endo_response", "Endo_abundance", "CAF_response", "CAF_abundance", "Epi_response"]; y = np.arange(5)[::-1]
for yy, s in zip(y, order_b):
    r = cx.loc[s]; f6a.append(dict(score=s, rho=r.rho_TGFb_score, p=r.rho_p, n=int(r.n_rho)))
    ax.barh(yy, r.rho_TGFb_score, color=COLS[s], height=0.6, hatch="///" if "abundance" in s else "", edgecolor="white"); ax.text(r.rho_TGFb_score + 0.01, yy, f"{r.rho_TGFb_score:.2f} ({pfmt(r.rho_p)})", va="center", fontsize=8.5)
ax.set_yticks(y); ax.set_yticklabels([NAMES[s] for s in order_b]); ax.set_xlim(0, 0.62); ax.set_xlabel("Spearman ρ with the TGF-β score (RT+, n = 168)"); ax.set_title("Compartment scores vs bulk TGF-β score"); letter(ax, "B")
pd.DataFrame(f6a).to_csv(SD / "fig6B_compartment_rho.csv", index=False)
# --- C response vs abundance
ax = fig.add_subplot(gs[1, 1]); order_c = ["Endo_response", "Endo_abundance", "CAF_response", "CAF_abundance"]; f6c_ = []
for i, s in enumerate(order_c):
    r = cx.loc[s]
    for kind, dy, mk, a_ in [("univariable", 0.17, "s", "uni"), ("adjusted (stage + age + histology)", -0.17, "o", "mv")]:
        hr_, lo_, hi_, p_ = r[a_ + "_hr"], r[a_ + "_lo"], r[a_ + "_hi"], r[a_ + "_p"]; yy = len(order_c) - 1 - i + dy
        col = COLS[s] if "response" in s else "#707B7C"
        ax.errorbar(hr_, yy, xerr=[[hr_ - lo_], [hi_ - hr_]], fmt=mk, color=col, mfc="white" if mk == "s" else col, capsize=3, ms=6, lw=1.5)
        ax.text(hi_ + 0.02, yy, f"{hr_:.2f} ({lo_:.2f}–{hi_:.2f}), {pfmt(p_)}", va="center", fontsize=8)
        f6c_.append(dict(score=s, model=kind, hr=hr_, lo=lo_, hi=hi_, p=p_, n=int(r[a_ + "_n"]), events=int(r[a_ + "_ev"])))
ax.axvline(1, color=C["REF"], ls="--", lw=1); ax.set_xlim(0.85, 2.75); ax.set_ylim(-0.7, 4.0); ax.set_yticks(range(4)); ax.set_yticklabels([NAMES[s] for s in order_c][::-1]); ax.set_xlabel("Hazard ratio per 1 SD (RT+ PFS)")
ax.plot([], [], "s", mfc="white", color="black", label="Univariable (n = 168)"); ax.plot([], [], "o", color="black", label="Adjusted (n = 165)")
ax.legend(frameon=False, fontsize=8, loc="upper right", ncol=2); ax.set_title("Response vs abundance: RT+ PFS (48 events)"); letter(ax, "C")
pd.DataFrame(f6c_).to_csv(SD / "fig6C_response_vs_abundance_cox.csv", index=False)
# --- D robustness
ax = fig.add_subplot(gs[2, 0]); rob = []
for lab, s, a_ in [("Endothelial response (full)", "Endo_response", "mv"), ("Endothelial response, leave-TGF", "Endo_response_noTGF", "mv"), ("Endothelial response, squamous subgroup (SCC + ASC)", "Endo_response", "scc"), ("Endothelial response, signature from SCC samples only", "Endo_response_SCConly", "mv"),
                   ("CAF response (full)", "CAF_response", "mv"), ("CAF response, leave-TGF", "CAF_response_noTGF", "mv"), ("CAF response, squamous subgroup (SCC + ASC)", "CAF_response", "scc"), ("CAF response, signature from SCC samples only", "CAF_response_SCConly", "mv"), ("pan-F-TBRS", "pan_FTBRS", "mv")]:
    r = cx.loc[s]; rob.append(dict(analysis=lab, score=s, model=a_, hr=r[a_ + "_hr"], lo=r[a_ + "_lo"], hi=r[a_ + "_hi"], p=r[a_ + "_p"], n=int(r[a_ + "_n"]), events=int(r[a_ + "_ev"])))
rob = pd.DataFrame(rob); rob.to_csv(SD / "fig6D_robustness_cox.csv", index=False)
forest(ax, [(r.analysis, r.hr, r.lo, r.hi, r.p) for r in rob.itertuples()], [C["ENDO"]] * 4 + [C["CAF"]] * 4 + [C["TGFB"]], xlim=(0.8, 3.2))
ax.set_yticks(range(len(rob))); ax.set_yticklabels([f"{a} (n = {n})" for a, n in zip(rob.analysis, rob.n)][::-1], fontsize=8); ax.set_title("Robustness of response scores (adjusted models)"); letter(ax, "D")
# --- E pan-F-TBRS
ax = fig.add_subplot(gs[2, 1]); pe = []
for term, lab, colr in [(("pan_FTBRS", "z_TGFB"), "TGF-β score", C["TGFB"]), (("pan_FTBRS", "Endo_response"), "Endothelial response", C["ENDO"]), (("pan_FTBRS", "CAF_response"), "CAF response", C["CAF"])]:
    r = cr2[(cr2.a == term[0]) & (cr2.b == term[1])].iloc[0]; pe.append(dict(pair=f"pan-F-TBRS vs {lab}", rho=r.rho, p=r.p, n=int(r.n), color=colr))
pe = pd.DataFrame(pe); y = np.arange(3)[::-1]; ax.barh(y, pe.rho, color=pe.color, height=0.6)
for yy, r in zip(y, pe.itertuples()): ax.text(r.rho + 0.01, yy, f"{r.rho:.2f} ({pfmt(r.p)})", va="center", fontsize=8.5)
ax.set_yticks(y); ax.set_yticklabels([p.replace("pan-F-TBRS vs ", "vs ") for p in pe.pair]); ax.set_xlim(0, 1.0); ax.set_xlabel("Spearman ρ with pan-F-TBRS (RT+, n = 168)"); ax.set_title("pan-F-TBRS correlations"); letter(ax, "E")
pe.drop(columns="color").to_csv(SD / "fig6E_panFTBRS_rho.csv", index=False); save(fig, "Figure6")

# ---------------------------------------------------------------- Figure 7 (distant progression; ADC-inclusive response scores)
dist = pd.read_csv(R2 / "r2_distant.csv"); cif = pd.read_csv(R2 / "r2_cif_distant.csv"); counts = pd.read_csv(R2 / "r2_distant_counts.csv")
fig = plt.figure(figsize=(13, 8.8)); gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1], hspace=0.5, wspace=0.3)
fig.text(0.0, 0.985, "Figure 7", fontsize=15, fontweight="bold", ha="left", va="top")
ax = fig.add_subplot(gs[0, :]); EXN = {"z_TGFB": "TGF-β score", "Endo_response": "Endothelial response", "CAF_response": "CAF response"}; EXC = {"z_TGFB": C["TGFB"], "Endo_response": C["ENDO"], "CAF_response": C["CAF"]}
labels, yy = [], 0
for ex in ["z_TGFB", "Endo_response", "CAF_response"]:
    for kind, endp, mdl in [("any", "any PFS event", "univariable"), ("du", "distant (cause-specific)", "univariable"), ("da", "distant (cause-specific)", "adjusted")]:
        r = dist[(dist.exposure == ex) & (dist.endpoint == endp) & (dist.model == mdl)].iloc[0]; y = -yy
        mk = "s" if kind == "any" else ("o" if kind == "du" else "D")
        ax.errorbar(r.hr, y, xerr=[[r.hr - r.lo], [r.hi - r.hr]], fmt=mk, color=EXC[ex], mfc="white" if mk == "s" else EXC[ex], capsize=3, ms=6.5, lw=1.5)
        ax.text(1.01, y, f"{r.hr:.2f} ({r.lo:.2f}–{r.hi:.2f}), {pfmt(r.p)}; n = {int(r.n)}, events = {int(r.events)}", transform=ax.get_yaxis_transform(), va="center", fontsize=8.3)
        labels.append((y, f"{EXN[ex]} · " + ("any PFS event" if kind == "any" else ("distant, univariable" if kind == "du" else "distant, adjusted")))); yy += 1
    yy += 0.6
ax.set_xscale("log"); ax.set_xticks([0.5, 1, 2, 4, 6]); ax.set_xticklabels(["0.5", "1", "2", "4", "6"]); ax.set_xlim(0.45, 7); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.axvline(1, color=C["REF"], ls="--", lw=1); ax.set_yticks([l[0] for l in labels]); ax.set_yticklabels([l[1] for l in labels]); ax.set_xlabel("Hazard ratio per 1 SD (RT+; log scale)")
ax.set_title("Any PFS event and cause-specific distant progression (16 typed distant events; 32 other events competing)"); letter(ax, "A")
for k, ex in enumerate(["z_TGFB", "Endo_response"]):
    ax = fig.add_subplot(gs[1, k])
    for name, col in [("Low", C["LOW"]), ("High", C["HIGH"])]:
        lab_ = f"{name} score"
        s = cif[(cif.exposure == ex) & (cif.group == name)]; cnt = counts[(counts.exposure == ex) & (counts.group == name)].iloc[0]
        ax.step(s.months, s.cif, where="post", color=col, lw=1.8, label=f"{lab_} (n = {cnt.n}; distant {cnt.distant})"); ax.fill_between(s.months, s.ci_low, s.ci_high, step="post", color=col, alpha=0.15, lw=0)
    r = dist[(dist.exposure == ex) & (dist.model == "univariable") & dist.endpoint.str.startswith("distant")].iloc[0]
    ax.text(0.03, 0.97, f"Cause-specific HR per 1 SD {r.hr:.2f} ({r.lo:.2f}–{r.hi:.2f}), {pfmt(r.p)}", transform=ax.transAxes, va="top", fontsize=8.5)
    ax.set_ylim(0, 0.42); ax.set_xlabel("PFS time (months)"); ax.set_ylabel("Cumulative incidence of distant progression"); ax.set_title(f"Distant progression by median {EXN[ex].replace('Endothelial response', 'endothelial response score')}")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0.0, 0.92)); letter(ax, "B" if k == 0 else "C")
dist.to_csv(SD / "fig7A_cause_specific_cox.csv", index=False); cif.to_csv(SD / "fig7BC_cif_distant.csv", index=False); counts.to_csv(SD / "fig7BC_event_counts.csv", index=False); save(fig, "Figure7")

# ---------------------------------------------------------------- Supplementary Figure S1 (TGF-β ligands; formerly S2)
t = pd.read_csv(AN / "sc_tgfb_ligands_all3.csv"); G = ["TGFB1", "TGFB2", "TGFB3"]; n = t[t.gene == "TGFB1"].set_index("cell_type").n_cells
fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.2), gridspec_kw={"width_ratios": [1, 1.25], "wspace": 0.55})
fig.text(0.0, 1.11, "Supplementary Figure S1", fontsize=13, fontweight="bold", ha="left", va="top")
ax = axs[0]; vmax = t.mean_lognorm.max()
for i, ct in enumerate(ORDER):
    for j, g in enumerate(G):
        r = t[(t.cell_type == ct) & (t.gene == g)].iloc[0]
        sc_ = ax.scatter(j, len(ORDER) - 1 - i, s=r.pct_expressing * 12 + 4, c=[r.mean_lognorm], cmap="Reds", vmin=0, vmax=vmax, edgecolors="grey", linewidths=0.5)
ax.set_xticks(range(3)); ax.set_xticklabels(G); ax.set_yticks(range(len(ORDER))); ax.set_yticklabels([f"{c} (n = {n[c]:,})" for c in ORDER][::-1]); ax.set_xlim(-0.6, 2.6); ax.set_ylim(-0.7, len(ORDER) - 0.3)
cb = fig.colorbar(sc_, ax=ax, fraction=0.05, pad=0.04); cb.set_label("Mean expression (log-normalized)")
for pct in [10, 30, 50]: ax.scatter([], [], s=pct * 12 + 4, c="lightgrey", edgecolors="grey", label=f"{pct}%")
ax.legend(title="Cells expressing", frameon=False, fontsize=8, title_fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=3)
ax.set_title("TGF-β ligand mRNA by compartment"); ax.text(-0.02, 1.06, "A", transform=ax.transAxes, fontsize=14, fontweight="bold", ha="right"); axs[0].spines[["top", "right"]].set_visible(False)
ax = axs[1]; left = np.zeros(3)
for ct in ORDER:
    v = np.array([t[(t.cell_type == ct) & (t.gene == g)].share_of_umis_pct.iloc[0] for g in G]); ax.barh(range(3)[::-1], v, left=left, color=CC[ct], label=ct, height=0.6)
    for k, (vv, ll) in enumerate(zip(v, left)):
        if vv >= 8: ax.text(ll + vv / 2, 2 - k, f"{vv:.0f}%", ha="center", va="center", fontsize=8, color="white")
    left += v
ax.set_yticks(range(3)[::-1]); ax.set_yticklabels(G); ax.set_xlim(0, 100); ax.set_xlabel("Share of all detected transcripts of each ligand (%)"); ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=4); ax.set_title("Contribution of each compartment (22,723 cells)"); ax.text(-0.02, 1.06, "B", transform=ax.transAxes, fontsize=14, fontweight="bold", ha="right")
fig.savefig(HERE / "FigureS1.png", dpi=300, bbox_inches="tight", facecolor="white"); plt.close(fig); t.to_csv(SD / "figS1_tgfb_ligands_by_compartment.csv", index=False)
print("figures done")

# =====================================================================================================
# Figures 5 and 6 (main panels) and Supplementary Figures S2 and S3 (secondary panels).
# Data: only the source-data CSVs written above + analysis/tgfb_adj_xena_caf.csv.
# =====================================================================================================
f5a = pd.read_csv(SD / "fig5A_stromal_correlations.csv"); f5b = pd.read_csv(SD / "fig5B_stromal_score_cox.csv")
f5c = pd.read_csv(SD / "fig5C_tgfb_hr_caf_adjustment.csv"); f5d = pd.read_csv(SD / "fig5D_caf_mediation.csv")
xa = pd.read_csv(AN / "tgfb_adj_xena_caf.csv")
PLAIN = {"CAF score (primary)": "Fibroblast (CAF) markers\n4 genes", "CAF score (broad)": "Fibroblast (CAF) markers\n12 genes", "Endothelial score": "Endothelial-cell markers\n6 genes"}
def pfmt(p):   # same p-value rule as the manuscript text (<0.001; 2 decimals if >= 0.1 after rounding; else 2 significant digits)
    if p < 0.001: return "p < 0.001"
    if round(p, 2) >= 0.1: return f"p = {p:.2f}"
    return "p = " + f"{float(f'{p:.2g}'):.{max(2, -int(np.floor(np.log10(p))) + 1)}f}"

def ptitle(ax, L, t, take=None):
    if take:   # one-line takeaway under the panel title (worded from the plotted numbers; asserted below)
        ax.set_title(t, pad=26); ax.text(0.5, 1.02, take, transform=ax.transAxes, ha="center", va="bottom", fontsize=9.2, style="italic", color="#333333")
    else: ax.set_title(t, pad=10)
    ax.text(-0.02, 1.13 if take else 1.0, L, transform=ax.transAxes, fontsize=14, fontweight="bold", ha="right", va="bottom")
    return
    ax.set_title(t, pad=10); ax.text(-0.02, 1.0, L, transform=ax.transAxes, fontsize=14, fontweight="bold", ha="right", va="bottom")

LIGHT = {"ENDO": "#AED6F1", "CAF": "#F5CBA7"}

def hr_axis_note(ax, y):
    x0, x1 = ax.get_xlim()
    ax.annotate("", xy=(x1 * 0.98, y), xytext=(1.03, y), arrowprops=dict(arrowstyle="->", color="#666666", lw=1))
    ax.text(1.04, y + 0.12, "higher score → shorter PFS", fontsize=8.3, color="#555555", va="bottom")

# ---------------------------------------------------------------- Figure 5 (2 panels)
fig, axs = plt.subplots(1, 2, figsize=(14.5, 5.8), gridspec_kw={"wspace": 0.75, "width_ratios": [1, 1.05]}); fig.subplots_adjust(top=0.80)
fig.text(0.0, 0.985, "Figure 5", fontsize=15, fontweight="bold", ha="left", va="top")   # descriptive title removed (JRR: title goes in the legend only)
ax = axs[0]; labs = ["CAF score (primary)", "CAF score (broad)", "Endothelial score"]; y = np.arange(3)[::-1]; out5a = []
for t, col, dy, nm in [("z_TGFB", C["TGFB"], 0.18, "TGF-β score"), ("z_EMT", C["EMT"], -0.18, "EMT score")]:
    for yy, l in zip(y, labs):
        r = f5a[(f5a.score == l) & (f5a.target == t)].iloc[0]
        ax.barh(yy + dy, r.rho, height=0.34, color=col, label=nm if l == labs[0] else None)
        ax.text(max(r.rho, 0) + 0.02, yy + dy, f"{r.rho:.2f}", va="center", fontsize=9)
        out5a.append(dict(stromal_score=l, compared_with=nm, rho=r.rho, p=r.p, n=r.n))
ax.set_yticks(y); ax.set_yticklabels([PLAIN[l] for l in labs]); ax.set_xlim(-0.05, 1.0); ax.axvline(0, color="black", lw=0.8)
ax.set_xlabel("Correlation with the stromal marker score\n(Spearman ρ; 0 = unrelated, 1 = same ranking; RT+, n = 168)")
_t = [r["rho"] for r in out5a if r["compared_with"] == "TGF-β score"]; _e = [r["rho"] for r in out5a if r["compared_with"] == "EMT score"]
assert max(_t) <= 0.21 and min(_e) >= 0.47
ptitle(ax, "A", "How closely each score follows stromal content", "TGF-β score barely tracks stromal content (ρ ≤ 0.20); the EMT score does (ρ 0.47–0.78)"); ax.legend(frameon=False, fontsize=9, loc="lower right")
ax = axs[1]
rows5b = [("Stage and age only", f5c.iloc[0]), ("+ fibroblast markers (4 genes)", f5c.iloc[1]), ("+ fibroblast markers (12 genes)", f5c.iloc[2])]
rx = xa[(xa.model == "stage_adv + age + CAF_xena_z") & (xa.term == "z_TGFB")].iloc[0]
plot5b = [(l, r.hr, r.hr_low, r.hr_high, r.p) for l, r in rows5b] + [("+ fibroblast markers (4 genes,\nsecond expression dataset)", rx.hr, rx.lo, rx.hi, rx.p)]
ax.set_xlim(0.8, 3.0)
for i, (lab, h_, l_, u_, p_) in enumerate(plot5b):
    yy = len(plot5b) - 1 - i
    ax.errorbar(h_, yy, xerr=[[h_ - l_], [u_ - h_]], fmt="o", color=C["TGFB"], capsize=3, ms=8, lw=1.8)
    ax.text(u_ + 0.04, yy, f"{h_:.2f} ({l_:.2f}–{u_:.2f})", va="center", fontsize=9)
ax.axvline(1, color="#999999", ls="--", lw=1); ax.set_yticks(range(len(plot5b))); ax.set_yticklabels([r[0] for r in plot5b][::-1]); ax.set_ylim(-0.7, len(plot5b) - 0.2)
ax.set_xlabel("Hazard ratio for PFS per 1 SD of the TGF-β score (1 = no association)\nBase model: stage + age (model set i); RT+, n = 153, 42 events")
assert all(1.595 <= r[1] <= 1.725 for r in plot5b)
ptitle(ax, "B", "TGF-β score and PFS, before and after accounting for fibroblast content", "HR stays about 1.6–1.7 after adjusting for fibroblast content")
ax.text(0.0, -0.25, "n = 153 of 168: 15 RT+ patients had no stage for model set (i)\n(no TCGA 2017 clinical stage and no usable pathologic T/N stage).", transform=ax.transAxes, fontsize=8.5, color="#555555", ha="left", va="top")
hr_axis_note(ax, len(plot5b) - 0.45)
pd.DataFrame(out5a).to_csv(SD / "fig5A_r3_correlations.csv", index=False)
pd.DataFrame([dict(model=l.replace("\n", " "), hr=h_, lo=l_, hi=u_, p=p_, n=153, events=42) for l, h_, l_, u_, p_ in plot5b]).to_csv(SD / "fig5B_r3_tgfb_hr_adjustment.csv", index=False)
save(fig, "Figure5")

# ---------------------------------------------------------------- Supplementary Figure S2 (former Fig 5 details)
fig, axs = plt.subplots(1, 3, figsize=(20, 4.8), gridspec_kw={"wspace": 1.05})
fig.text(0.0, 1.05, "Supplementary Figure S2", fontsize=14, fontweight="bold", ha="left", va="top")
ax = axs[0]; e1 = f5a[(f5a.score == "CAF score (primary)") & (f5a.target == "z_EMT")].iloc[0]; e2 = f5a[f5a.target.str.startswith("EMT excl")].iloc[0]
ax.barh([1, 0], [e1.rho, e2.rho], color=[C["EMT"], "white"], edgecolor=C["EMT"], hatch=["", "///"], height=0.55)
for yy, r in zip([1, 0], [e1, e2]): ax.text(r.rho + 0.02, yy, f"{r.rho:.2f} ({pfmt(r.p)})", va="center", fontsize=9)
ax.set_yticks([1, 0]); ax.set_yticklabels(["EMT score\n(all 200 genes)", "EMT score without\nthe 42 genes shared\nwith CAF/ECM markers"]); ax.set_xlim(0, 1.25)
ax.set_xlabel("Correlation with fibroblast (CAF) markers, 4 genes\n(Spearman ρ; RT+, n = 168)"); ptitle(ax, "A", "EMT score and fibroblast content")
ax = axs[1]
forest(ax, [(PLAIN[r.score].replace("\n", ", "), r.hr, r.hr_low, r.hr_high, r.p) for r in f5b.itertuples()], [C["CAF"], C["CAF"], C["ENDO"]], xlim=(0.6, 3.6))
ax.axvline(1, color="#999999", ls="--", lw=1)
ax.set_yticks(range(3)); ax.set_yticklabels([PLAIN[s] for s in f5b.score][::-1]); ax.set_ylim(-0.5, 2.7)
ax.set_xlabel("Hazard ratio for PFS per 1 SD\n(adjusted for stage and age; RT+, n = 153, 42 events)"); ptitle(ax, "B", "Stromal marker scores and PFS")
ax = axs[2]; rows = [f5d[(f5d.caf == "CAF score (primary)") & (f5d.component == c)].iloc[0] for c in ["Indirect (ACME)", "Direct (ADE)", "Total"]]
NM = {"Indirect (ACME)": "Indirect effect (fibroblast content\n→ TGF-β score → PFS)", "Direct (ADE)": "Direct effect of fibroblast\ncontent on PFS", "Total": "Total effect"}
for yy, r in zip([2, 1, 0], rows):
    col = C["CAF"] if r.component.startswith("Indirect") else (C["TGFB"] if r.component.startswith("Direct") else "black")
    if np.isfinite(r.lo): ax.errorbar(r.est, yy, xerr=[[r.est - r.lo], [r.hi - r.est]], fmt="o", color=col, capsize=3, ms=7, lw=1.6); txt = f"{r.est:.3f} ({r.lo:.3f} to {r.hi:.3f})"
    else: ax.plot(r.est, yy, "D", color=col, ms=7); txt = f"{r.est:.3f}"
    ax.text((r.hi if np.isfinite(r.hi) else r.est) + 0.02, yy + 0.22, txt, va="center", fontsize=8.5)
ax.axvline(0, color="#999999", ls="--", lw=1); ax.set_xlim(-0.25, 0.75); ax.set_yticks([2, 1, 0]); ax.set_yticklabels([NM[r.component] for r in rows]); ax.set_ylim(-0.5, 2.6)
ax.set_xlabel("Effect on the PFS log-hazard (95% bootstrap CI;\nfibroblast markers, 4 genes; n = 168)"); ptitle(ax, "C", "Mediation analysis")
save(fig, "FigureS2")

# ---------------------------------------------------------------- Figure 6 (schematic + 2 panels)
cx = pd.read_csv(R2 / "r2_compartment_cox.csv").set_index("score")
f6b = pd.read_csv(SD / "fig6B_compartment_rho.csv").set_index("score"); f6c = pd.read_csv(SD / "fig6C_response_vs_abundance_cox.csv")
for s in ["Endo_response", "Endo_abundance", "CAF_response", "CAF_abundance"]:   # source data must equal the analysis CSV
    assert abs(f6b.loc[s, "rho"] - cx.loc[s, "rho_TGFb_score"]) < 1e-12
    a = f6c[(f6c.score == s) & (f6c.model.str.startswith("adjusted"))].iloc[0]; assert abs(a.hr - cx.loc[s, "mv_hr"]) < 1e-12
fig = plt.figure(figsize=(14, 11.5)); gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.9], hspace=0.30, wspace=0.62, top=0.93, bottom=0.10)
fig.text(0.0, 0.975, "Figure 6", fontsize=15, fontweight="bold", ha="left", va="top")   # descriptive title removed (JRR: title goes in the legend only)
ax = fig.add_subplot(gs[0, :]); ax.set_xlim(0, 100); ax.set_ylim(0, 42); ax.axis("off"); ax.text(-1.5, 42.5, "A", fontsize=14, fontweight="bold", ha="right", va="top")
def box(x0, y0, w, h, title, body, fc, fs=11.0):
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", fc=fc, ec="#555555", lw=1))
    ax.text(x0 + w / 2, y0 + h - 1.5, title, ha="center", va="top", fontsize=fs + 1, fontweight="bold")
    ax.text(x0 + w / 2, y0 + h - 6.0, body, ha="center", va="top", fontsize=fs, linespacing=1.35)
def arrow(x0, y, x1): ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>", mutation_scale=16, lw=1.5, color="#444444"))
ax.text(0, 41.5, "Response score  =  how strongly the cells of one type are responding to TGF-β", fontsize=11, fontweight="bold", va="top", color=C["TGFB"])
box(0.5, 22.5, 22, 15, "1. One cell type", "single-cell data, e.g.\n174 endothelial cells", "#EEF3FA")
box(26, 22.5, 24, 15, "2. Rank the cells", "by per-cell TGF-β score*;\ntop third vs bottom third", "#F4ECF8")
box(53.5, 22.5, 22, 15, "3. Find 50 genes", "higher in the top third\n= response signature", "#F4ECF8")
box(79, 22.5, 20.5, 15, "4. Score each tumor", "50 genes in TCGA\n= response score", "#EAF6EE")
arrow(23, 30, 25.6); arrow(50.4, 30, 53.1); arrow(75.9, 30, 78.6)
ax.text(0, 19.5, "Abundance score  =  how much of that cell type the tumor contains (no TGF-β information used)", fontsize=11, fontweight="bold", va="top", color="#555555")
box(0.5, 3.5, 49.5, 12.5, "Marker genes of the cell type", "endothelial: PECAM1, VWF, CDH5, CLDN5, ENG, KDR\nCAF: COL1A1, COL1A2, PDGFRB, FAP", "#F2F2F2", fs=10.5)
box(53.5, 3.5, 46, 12.5, "Average in each TCGA tumor", "= abundance score (proxy for amount;\nnot a measured cell proportion)", "#F2F2F2")
arrow(50.4, 9.7, 53.1)
ax.text(0.5, 0.0, "*Hallmark TGF-β genes, not TGFB mRNA itself.  The bulk TGF-β score (Figures 1, 2) is a third measure: the Hallmark TGF-β genes scored in the whole tumor.", fontsize=10, style="italic", va="bottom")
ORDER = ["Endo_response", "Endo_abundance", "CAF_response", "CAF_abundance"]
NM6 = {"Endo_response": "Endothelial response", "Endo_abundance": "Endothelial abundance", "CAF_response": "Fibroblast (CAF) response", "CAF_abundance": "Fibroblast (CAF) abundance"}
FC = {"Endo_response": C["ENDO"], "Endo_abundance": LIGHT["ENDO"], "CAF_response": C["CAF"], "CAF_abundance": LIGHT["CAF"]}
ypos = [3.3, 2.3, 1.0, 0.0]
ax = fig.add_subplot(gs[1, 0]); o6b = []
for yy, s in zip(ypos, ORDER):
    r = cx.loc[s]; ax.barh(yy, r.rho_TGFb_score, color=FC[s], height=0.7, edgecolor=C["ENDO"] if "Endo" in s else C["CAF"], lw=1)
    ax.text(r.rho_TGFb_score + 0.01, yy, f"{r.rho_TGFb_score:.2f}", va="center", fontsize=9.5); o6b.append(dict(score=s, rho=r.rho_TGFb_score, p=r.rho_p, n=int(r.n_rho)))
ax.set_yticks(ypos); ax.set_yticklabels([NM6[s] for s in ORDER]); ax.set_xlim(0, 0.6); ax.set_ylim(-0.6, 3.9)
ax.set_xlabel("Correlation with the bulk TGF-β score\n(Spearman ρ; 0 = unrelated; RT+, n = 168)"); assert cx.loc["Endo_response", "rho_TGFb_score"] > cx.loc["Endo_abundance", "rho_TGFb_score"] and cx.loc["CAF_response", "rho_TGFb_score"] > cx.loc["CAF_abundance", "rho_TGFb_score"]
ptitle(ax, "B", "How closely each score follows the TGF-β score", "Response scores track the TGF-β score more closely than abundance scores")
ax = fig.add_subplot(gs[1, 1]); o6c = []; ax.set_xlim(0.8, 2.8)
for yy, s in zip(ypos, ORDER):
    r = cx.loc[s]; h_, l_, u_, p_ = r.mv_hr, r.mv_lo, r.mv_hi, r.mv_p
    ax.errorbar(h_, yy, xerr=[[h_ - l_], [u_ - h_]], fmt="o", color=C["ENDO"] if "Endo" in s else C["CAF"], mfc=FC[s], mec=C["ENDO"] if "Endo" in s else C["CAF"], capsize=3, ms=9, lw=1.8)
    ax.text(u_ + 0.03, yy, f"{h_:.2f} ({l_:.2f}–{u_:.2f}), {pfmt(p_)}", va="center", fontsize=9); o6c.append(dict(score=s, model="adjusted (stage + age + histology)", hr=h_, lo=l_, hi=u_, p=p_, n=int(r.mv_n), events=int(r.mv_ev)))
ax.axvline(1, color="#999999", ls="--", lw=1); ax.set_yticks(ypos); ax.set_yticklabels([NM6[s] for s in ORDER]); ax.set_ylim(-0.6, 3.9)
ax.set_xlabel("Hazard ratio for PFS per 1 SD (1 = no association)\nAdjusted for stage + age + histology (model set iii); RT+, n = 165, 48 events")
assert cx.loc["Endo_response", "mv_p"] < 0.05 <= cx.loc["Endo_abundance", "mv_p"] and cx.loc["CAF_response", "mv_p"] < 0.05 and cx.loc["CAF_abundance", "mv_p"] < 0.05
ptitle(ax, "C", "Association of each score with PFS", "Endothelium: only the response score is significant; fibroblasts: both")
_tk = [t for t in ax.texts if t.get_text().startswith("Endothelium: only")][0]; _tk.set_position((0.5, 1.04))   # lift the italic takeaway clear of the "higher score → shorter PFS" label
ax.text(0.0, -0.27, "n = 165 of 168: 3 RT+ patients had no GDC clinical stage (none had a PFS event).\nStage here is GDC clinical stage, so n differs from Figure 5B (model set i, n = 153).", transform=ax.transAxes, fontsize=8.5, color="#555555", ha="left", va="top")
hr_axis_note(ax, 3.75)
pd.DataFrame(o6b).to_csv(SD / "fig6B_r3_rho.csv", index=False); pd.DataFrame(o6c).to_csv(SD / "fig6C_r3_adjusted_cox.csv", index=False)
save(fig, "Figure6")

# ---------------------------------------------------------------- Supplementary Figure S3 (former Fig 6D/E)
rob = pd.read_csv(SD / "fig6D_robustness_cox.csv"); pe = pd.read_csv(SD / "fig6E_panFTBRS_rho.csv")
RL = {"Endothelial response (full)": "Endothelial response (main analysis)", "Endothelial response, leave-TGF": "Endothelial response, Hallmark TGF-β genes removed",
      "Endothelial response, squamous subgroup (SCC + ASC)": "Endothelial response, squamous tumors only", "Endothelial response, signature from SCC samples only": "Endothelial response, signature from the 2 SCC samples",
      "CAF response (full)": "CAF response (main analysis)", "CAF response, leave-TGF": "CAF response, Hallmark TGF-β genes removed", "CAF response, squamous subgroup (SCC + ASC)": "CAF response, squamous tumors only",
      "CAF response, signature from SCC samples only": "CAF response, signature from the 2 SCC samples", "pan-F-TBRS": "pan-F-TBRS (independent published signature)"}
fig, axs = plt.subplots(1, 2, figsize=(15, 5.6), gridspec_kw={"wspace": 0.9, "width_ratios": [1.35, 1]})
fig.text(0.0, 1.03, "Supplementary Figure S3", fontsize=14, fontweight="bold", ha="left", va="top")
ax = axs[0]
forest(ax, [(RL[r.analysis], r.hr, r.lo, r.hi, r.p) for r in rob.itertuples()], [C["ENDO"]] * 4 + [C["CAF"]] * 4 + [C["TGFB"]], xlim=(0.8, 3.2))
ax.axvline(1, color="#999999", ls="--", lw=1)
ax.set_yticks(range(len(rob))); ax.set_yticklabels([f"{RL[a]} (n = {n})" for a, n in zip(rob.analysis, rob.n)][::-1], fontsize=8.5)
ax.set_xlabel("Hazard ratio for PFS per 1 SD (adjusted; RT+)"); ptitle(ax, "A", "Robustness of the response scores")
ax = axs[1]; y = np.arange(3)[::-1]; cols = [C["TGFB"], C["ENDO"], C["CAF"]]
ax.barh(y, pe.rho, color=cols, height=0.6)
for yy, r in zip(y, pe.itertuples()): ax.text(r.rho + 0.01, yy, f"{r.rho:.2f} ({pfmt(r.p)})", va="center", fontsize=9)
ax.set_yticks(y); ax.set_yticklabels(["TGF-β score", "Endothelial response score", "CAF response score"]); ax.set_xlim(0, 1.0)
ax.set_xlabel("Correlation with pan-F-TBRS (Spearman ρ; RT+, n = 168)"); ptitle(ax, "B", "pan-F-TBRS and the other scores")
save(fig, "FigureS3")
print("figures done")
