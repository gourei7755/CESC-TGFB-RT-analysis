#!/usr/bin/env python3
"""Task 4 — statistical rigor pack for RT+ TGF-β / compartment response.

- Endo/CAF response + abundance from results/rtplus_compartment_scores.csv when present.
- progression_type from GDC NTE is sparse → cause-specific Cox + CIF on typed subset with caveat.
- State-vs-abundance forest: figures/4_state_vs_abundance.png; 情形 A/B auto-judged (no tuning).
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import AalenJohansenFitter, CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
from sklearn.metrics import roc_curve

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rigor_common import (  # noqa: E402
    CONFIG,
    FIG,
    OUT,
    SEED,
    cox_table,
    fmt_hr,
    load_compart,
    load_master,
    zscore,
)

np.random.seed(SEED)


def ph_check(df: pd.DataFrame, covars: list[str], label: str) -> list[dict]:
    use = df[[CONFIG["COL_PFS_T"], CONFIG["COL_PFS_E"], *covars]].dropna()
    rows = []
    if len(use) < 30 or use[CONFIG["COL_PFS_E"]].sum() < 8:
        return [{"model": label, "term": "ALL", "ph_p": np.nan, "violate": False,
                 "n": len(use), "note": "underpowered PH test"}]
    cph = CoxPHFitter()
    cph.fit(use, duration_col=CONFIG["COL_PFS_T"], event_col=CONFIG["COL_PFS_E"])
    try:
        ph = proportional_hazard_test(cph, use, time_transform="rank")
        # ph.summary index = covariates
        for term in covars:
            if term not in ph.summary.index:
                continue
            p = float(ph.summary.loc[term, "p"])
            rows.append({
                "model": label, "term": term, "ph_p": p,
                "violate": bool(p < 0.05), "n": len(use), "note": "",
            })
    except Exception as e:
        rows.append({"model": label, "term": "ALL", "ph_p": np.nan, "violate": False,
                     "n": len(use), "note": f"ph_failed:{e}"})
    return rows


def stratified_cox(df: pd.DataFrame, exposure: str, strata: list[str], label: str) -> list[dict]:
    covars = [exposure, CONFIG["COL_STAGE"], "AGE_perSD", CONFIG["COL_HISTO"]]
    keep = [c for c in covars if c not in strata]
    use = df[[CONFIG["COL_PFS_T"], CONFIG["COL_PFS_E"], *covars]].dropna()
    if len(use) < 20:
        return cox_table(df, keep, label + " (strata skipped)")
    try:
        cph = CoxPHFitter()
        cph.fit(
            use, duration_col=CONFIG["COL_PFS_T"], event_col=CONFIG["COL_PFS_E"],
            strata=strata,
        )
        rows = []
        for term in keep:
            if term not in cph.summary.index:
                continue
            s = cph.summary.loc[term]
            rows.append({
                "model": label, "term": term,
                "hr": float(s["exp(coef)"]),
                "hr_low": float(s["exp(coef) lower 95%"]),
                "hr_high": float(s["exp(coef) upper 95%"]),
                "p": float(s["p"]),
                "n": len(use), "events": int(use[CONFIG["COL_PFS_E"]].sum()),
                "note": f"strata={strata}",
            })
        return rows
    except Exception as e:
        return [{"model": label, "term": exposure, "hr": np.nan, "hr_low": np.nan,
                 "hr_high": np.nan, "p": np.nan, "n": len(use),
                 "events": int(use[CONFIG["COL_PFS_E"]].sum()), "note": f"strata_fail:{e}"}]


def youden_cutoff(x: pd.Series, time: pd.Series, event: pd.Series, horizon: float = 12.0) -> float:
    """Optimal threshold for 12-mo PFS status via Youden on ROC."""
    # status: event by horizon = 1; censored before horizon excluded; event-free past horizon = 0
    y = []
    xx = []
    for xi, t, e in zip(x, time, event):
        if pd.isna(xi) or pd.isna(t) or pd.isna(e):
            continue
        if t < horizon and e == 0:
            continue  # unknown status
        label = 1 if (e == 1 and t <= horizon) else 0
        if t >= horizon:
            label = 0 if not (e == 1 and t <= horizon) else 1
            # if survived past horizon without event by horizon
            label = 1 if (e == 1 and t <= horizon) else 0
        y.append(label)
        xx.append(xi)
    if len(set(y)) < 2 or len(y) < 20:
        return float(np.nanmedian(x))
    fpr, tpr, thr = roc_curve(y, xx)
    j = tpr - fpr
    return float(thr[int(np.argmax(j))])


def cutoff_models(df: pd.DataFrame, exposure: str) -> tuple[list[dict], None]:
    rows = []
    d = df.dropna(subset=[exposure, CONFIG["COL_PFS_T"], CONFIG["COL_PFS_E"]]).copy()
    # (i) continuous
    rows += cox_table(d, [exposure], f"RT+ uni continuous | {exposure}")
    # (ii) median
    med = d[exposure].median()
    d["high_med"] = (d[exposure] >= med).astype(float)
    rows += cox_table(d, ["high_med"], f"RT+ uni median-split | {exposure}")
    # (iii) Youden
    thr = youden_cutoff(d[exposure], d[CONFIG["COL_PFS_T"]], d[CONFIG["COL_PFS_E"]], 12.0)
    d["high_youden"] = (d[exposure] >= thr).astype(float)
    rows += cox_table(d, ["high_youden"], f"RT+ uni Youden12 | {exposure} thr={thr:.3f}")

    # KM plots
    FIG.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8))
    for ax, col, title in [
        (axes[0], "high_med", f"Median split (thr={med:.2f})"),
        (axes[1], "high_youden", f"Youden 12-mo (thr={thr:.2f})"),
    ]:
        km = KaplanMeierFitter()
        for lab, sub in d.groupby(col):
            km.fit(sub[CONFIG["COL_PFS_T"]], sub[CONFIG["COL_PFS_E"]],
                   label=("High" if lab == 1 else "Low"))
            km.plot_survival_function(ax=ax)
        a = d[d[col] == 0]
        b = d[d[col] == 1]
        if len(a) and len(b):
            lr = logrank_test(a[CONFIG["COL_PFS_T"]], b[CONFIG["COL_PFS_T"]],
                              a[CONFIG["COL_PFS_E"]], b[CONFIG["COL_PFS_E"]])
            ax.set_title(f"{title}\nlog-rank p={lr.p_value:.3g}")
        ax.set_xlabel("PFS (months)")
        ax.set_ylabel("Survival")
    fig.suptitle(f"RT+ cutoff KM — {exposure}")
    fig.tight_layout()
    fig.savefig(FIG / f"4_3_cutoff_KM_{exposure}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    return rows


def competing_risk(df: pd.DataFrame, exposure: str) -> list[dict]:
    """CIF for distant progression; cause-specific Cox fallback."""
    rows = []
    d = df.dropna(subset=[exposure, CONFIG["COL_PFS_T"], CONFIG["COL_PFS_E"]]).copy()
    # event codes: 0 censor, 1 distant, 2 competing
    def code(row):
        pt = row[CONFIG["COL_PROG"]]
        if pt == "distant":
            return 1
        if row[CONFIG["COL_PFS_E"]] == 1:
            return 2  # locoregional / unknown / other
        return 0

    d["cr_event"] = d.apply(code, axis=1)
    d["high"] = (d[exposure] >= d[exposure].median()).astype(int)
    n_dist = int((d["cr_event"] == 1).sum())
    n_comp = int((d["cr_event"] == 2).sum())
    rows.append({
        "model": f"competing_risk_counts | {exposure}",
        "term": "n_distant/n_competing",
        "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": np.nan,
        "n": len(d), "events": n_dist,
        "note": f"distant={n_dist}, competing={n_comp}; NTE typing sparse",
    })

    # CIF plot
    FIG.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(5.5, 4))
    for lab, name, color in [(0, "Low", "#2980b9"), (1, "High", "#c0392b")]:
        sub = d[d["high"] == lab]
        if len(sub) < 5 or (sub["cr_event"] == 1).sum() < 1:
            continue
        aj = AalenJohansenFitter(calculate_variance=True)
        try:
            aj.fit(sub[CONFIG["COL_PFS_T"]], sub["cr_event"], event_of_interest=1, label=name)
            aj.plot(ax=ax, color=color)
        except Exception:
            continue
    ax.set_xlabel("Months")
    ax.set_ylabel("CIF (distant progression)")
    ax.set_title(f"RT+ CIF distant by {exposure} median\n(Gray's test not available in lifelines; NTE-sparse)")
    fig.tight_layout()
    fig.savefig(FIG / f"4_5_CIF_{exposure}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # Cause-specific Cox for distant: competing events are censored (not events)
    d["dist_event"] = (d["cr_event"] == 1).astype(int)
    n_dist_rt = int(d["dist_event"].sum())
    use_cs = d[[exposure, CONFIG["COL_STAGE"], "AGE_perSD", CONFIG["COL_HISTO"]]].copy()
    use_cs[CONFIG["COL_PFS_T"]] = d[CONFIG["COL_PFS_T"]].values
    use_cs[CONFIG["COL_PFS_E"]] = d["dist_event"].values
    use_cs = use_cs.dropna()
    if n_dist_rt < 5:
        rows.append({
            "model": f"RT+ cause-specific distant | {exposure}",
            "term": exposure, "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": np.nan,
            "n": len(use_cs), "events": n_dist_rt,
            "note": "too few typed distant events for cause-specific Cox",
        })
    else:
        for r in cox_table(use_cs, [exposure], f"RT+ cause-specific distant | {exposure}"):
            r["note"] = (r.get("note") or "") + f"; typed_distant_events={n_dist_rt}"
            rows.append(r)
        for r in cox_table(
            use_cs, [exposure, CONFIG["COL_STAGE"], "AGE_perSD", CONFIG["COL_HISTO"]],
            f"RT+ cause-specific distant MV | {exposure}",
        ):
            r["note"] = (r.get("note") or "") + f"; typed_distant_events={n_dist_rt}"
            rows.append(r)

    # Fine-Gray via sksurv if available
    try:
        from sksurv.linear_model import FineGrayCoxPHSurvivalAnalysis  # type: ignore
        # Build structured array
        y = np.array(
            [(e > 0, t) for e, t in zip(d["cr_event"], d[CONFIG["COL_PFS_T"]])],
            dtype=[("event", bool), ("time", float)],
        )
        # sksurv FineGray needs competing event indicators differently — version-dependent.
        # If API mismatch, fall through.
        rows.append({
            "model": f"FineGray attempt | {exposure}", "term": exposure,
            "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": np.nan,
            "n": len(d), "events": n_dist,
            "note": "sksurv Fine-Gray API not used (fallback cause-specific Cox above)",
        })
    except Exception:
        rows.append({
            "model": f"FineGray unavailable | {exposure}", "term": exposure,
            "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": np.nan,
            "n": len(d), "events": n_dist,
            "note": "no Fine-Gray; reported cause-specific Cox",
        })
    return rows


def bootstrap_cindex(df: pd.DataFrame, covars: list[str], B: int = 500) -> dict:
    """Harrell optimism-corrected c-index."""
    use = df[[CONFIG["COL_PFS_T"], CONFIG["COL_PFS_E"], *covars]].dropna().reset_index(drop=True)
    n = len(use)
    cph = CoxPHFitter()
    cph.fit(use, duration_col=CONFIG["COL_PFS_T"], event_col=CONFIG["COL_PFS_E"])
    apparent = float(cph.concordance_index_)

    rng = np.random.default_rng(SEED)
    opts = []
    for _ in range(B):
        idx = rng.integers(0, n, n)
        boot = use.iloc[idx]
        try:
            cph_b = CoxPHFitter()
            cph_b.fit(boot, duration_col=CONFIG["COL_PFS_T"], event_col=CONFIG["COL_PFS_E"])
            c_boot = float(cph_b.concordance_index_)
            # performance on original
            # lifelines: score on original via predict_partial_hazard ranking
            from lifelines.utils import concordance_index
            risk = cph_b.predict_partial_hazard(use)
            c_orig = float(concordance_index(
                use[CONFIG["COL_PFS_T"]], -risk, use[CONFIG["COL_PFS_E"]]
            ))
            opts.append(c_boot - c_orig)
        except Exception:
            continue
    optimism = float(np.mean(opts)) if opts else np.nan
    corrected = apparent - optimism if np.isfinite(optimism) else np.nan

    # 5-fold CV c-index
    from sklearn.model_selection import KFold
    kf = KFold(n_splits=5, shuffle=True, random_state=SEED)
    cvs = []
    for tr, te in kf.split(use):
        try:
            cph_cv = CoxPHFitter()
            cph_cv.fit(use.iloc[tr], duration_col=CONFIG["COL_PFS_T"], event_col=CONFIG["COL_PFS_E"])
            from lifelines.utils import concordance_index
            risk = cph_cv.predict_partial_hazard(use.iloc[te])
            cvs.append(float(concordance_index(
                use.iloc[te][CONFIG["COL_PFS_T"]], -risk, use.iloc[te][CONFIG["COL_PFS_E"]]
            )))
        except Exception:
            continue
    return {
        "n": n,
        "events": int(use[CONFIG["COL_PFS_E"]].sum()),
        "df_covariates": len(covars),
        "EPV": int(use[CONFIG["COL_PFS_E"]].sum()) / len(covars),
        "c_apparent": apparent,
        "optimism_mean": optimism,
        "c_optimism_corrected": corrected,
        "c_cv5_mean": float(np.mean(cvs)) if cvs else np.nan,
        "B": B,
        "n_boot_ok": len(opts),
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)

    df0 = load_master()
    df, exposures = load_compart(df0)
    rt = df[df[CONFIG["COL_RT"]] == 1].copy()

    todos = []
    if not Path(CONFIG["COMPART"]).exists():
        todos.append(
            "TODO: COMPART missing (`results/rtplus_compartment_scores.csv`). "
            "Endo_response / CAF_response not run — provide scores or gene lists."
        )
    print("Exposures available:", exposures)
    for t in todos:
        print(t)

    all_rows: list[dict] = []
    ph_rows: list[dict] = []
    mv_covars_base = [CONFIG["COL_STAGE"], "AGE_perSD", CONFIG["COL_HISTO"]]

    for exp in exposures:
        # 4.1 uni + MV
        all_rows += cox_table(rt, [exp], f"4.1 RT+ univariable | {exp}")
        all_rows += cox_table(rt, [exp, *mv_covars_base], f"4.1 RT+ multivariable | {exp}")

        # 4.2 PH
        ph = ph_check(rt, [exp, *mv_covars_base], f"4.2 PH | {exp}")
        ph_rows += ph
        viol = [r["term"] for r in ph if r.get("violate")]
        if viol:
            # re-fit with strata on violators (except continuous exposure)
            strata = [v for v in viol if v != exp and v != "AGE_perSD"]
            if strata:
                all_rows += stratified_cox(rt, exp, strata, f"4.2 RT+ MV strata({strata}) | {exp}")
            if exp in viol:
                # Continuous exposure violates PH: report time-split sensitivity (≤24 vs >24 mo)
                d = rt.dropna(subset=[exp, CONFIG["COL_PFS_T"], CONFIG["COL_PFS_E"], *mv_covars_base]).copy()
                early = d.copy()
                early["evt"] = ((early[CONFIG["COL_PFS_E"]] == 1) & (early[CONFIG["COL_PFS_T"]] <= 24)).astype(int)
                early["t"] = early[CONFIG["COL_PFS_T"]].clip(upper=24)
                early2 = early[[exp, *mv_covars_base]].copy()
                early2[CONFIG["COL_PFS_T"]] = early["t"].values
                early2[CONFIG["COL_PFS_E"]] = early["evt"].values
                all_rows += cox_table(
                    early2, [exp, *mv_covars_base],
                    f"4.2 RT+ MV time≤24mo (PH sensitivity) | {exp}",
                )
                all_rows.append({
                    "model": f"4.2 PH violation note | {exp}",
                    "term": exp, "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan,
                    "p": next(r["ph_p"] for r in ph if r["term"] == exp),
                    "n": len(d), "events": int(d[CONFIG["COL_PFS_E"]].sum()),
                    "note": "Schoenfeld PH violated for continuous exposure; see ≤24mo sensitivity + median-split KM",
                })

        # 4.3 cutoffs
        all_rows += cutoff_models(rt, exp)

        # 4.4 SCC-only
        scc = rt[rt[CONFIG["COL_HISTO"]] == 1].copy()
        all_rows += cox_table(
            scc, [exp, CONFIG["COL_STAGE"], "AGE_perSD"],
            f"4.4 RT+ SCC-only MV | {exp}",
        )

        # 4.5 competing risk
        all_rows += competing_risk(rt, exp)

    # ── State vs abundance (Endo/CAF) ──
    abund_exps = [
        c for c in [CONFIG["COL_ENDO_AB"], CONFIG["COL_CAF_AB"]]
        if c in rt.columns and rt[c].notna().sum() >= 20
    ]
    for exp in abund_exps:
        all_rows += cox_table(rt, [exp], f"4.S RT+ univariable | {exp}")
        all_rows += cox_table(rt, [exp, *mv_covars_base], f"4.S RT+ multivariable | {exp}")

    # 4.6 / 4.7 bootstrap on primary exposures (z_TGFB + Endo/CAF response)
    boot_rows = []
    for exp in exposures:
        boot = bootstrap_cindex(rt, [exp, *mv_covars_base], B=500)
        boot["exposure"] = exp
        boot_rows.append(boot)
        all_rows.append({
            "model": f"4.6/4.7 bootstrap c-index | {exp} MV",
            "term": "c_optimism_corrected",
            "hr": boot["c_optimism_corrected"], "hr_low": boot["c_apparent"],
            "hr_high": boot["c_cv5_mean"], "p": boot["EPV"],
            "n": boot["n"], "events": boot["events"],
            "note": (
                f"apparent={boot['c_apparent']:.3f}; optimism={boot['optimism_mean']:.3f}; "
                f"corrected={boot['c_optimism_corrected']:.3f}; CV5={boot['c_cv5_mean']:.3f}; "
                f"EPV={boot['EPV']:.2f}; df={boot['df_covariates']}"
            ),
        })
    pd.DataFrame(boot_rows).to_csv(OUT / "task4_bootstrap_cindex.csv", index=False)
    boot = next((b for b in boot_rows if b["exposure"] == CONFIG["COL_TGFB"]), boot_rows[0])

    out = pd.DataFrame(all_rows)
    out.to_csv(OUT / "task4_cox_summary.csv", index=False)
    pd.DataFrame(ph_rows).to_csv(OUT / "task4_ph_tests.csv", index=False)

    # Chinese summary helpers
    def pick(model_sub, term):
        sub = out[(out["model"].str.contains(model_sub, regex=False)) & (out["term"] == term)]
        return sub.iloc[0].to_dict() if len(sub) else None

    uni = pick("4.1 RT+ univariable | z_TGFB", "z_TGFB")
    mv = pick("4.1 RT+ multivariable | z_TGFB", "z_TGFB")
    scc_r = pick("4.4 RT+ SCC-only MV | z_TGFB", "z_TGFB")
    ph_exp = [r for r in ph_rows if r.get("term") == "z_TGFB"]
    ph_p = ph_exp[0]["ph_p"] if ph_exp else np.nan
    epv_note = "EPV<10，建议精简模型。" if boot["EPV"] < 10 else "EPV≥10。"

    # State vs abundance forest + 情形 A/B
    forest_items = []
    for lab, col in [
        ("Endo response", CONFIG["COL_ENDO"]),
        ("Endo abundance", CONFIG["COL_ENDO_AB"]),
        ("CAF response", CONFIG["COL_CAF"]),
        ("CAF abundance", CONFIG["COL_CAF_AB"]),
    ]:
        r = pick(f"4.1 RT+ multivariable | {col}", col) or pick(f"4.S RT+ multivariable | {col}", col)
        if r and np.isfinite(r.get("hr", np.nan)):
            forest_items.append((lab, r))

    if forest_items:
        fig, ax = plt.subplots(figsize=(7.2, 3.2))
        ylabels = [x[0] for x in forest_items]
        hrs = np.array([x[1]["hr"] for x in forest_items], dtype=float)
        los = np.array([x[1]["hr_low"] for x in forest_items], dtype=float)
        his = np.array([x[1]["hr_high"] for x in forest_items], dtype=float)
        ys = np.arange(len(ylabels))[::-1]
        ax.errorbar(
            hrs, ys,
            xerr=[hrs - los, his - hrs],
            fmt="o", color="#2c3e50", capsize=4,
        )
        ax.axvline(1.0, color="gray", ls="--", lw=1)
        ax.set_yticks(ys)
        ax.set_yticklabels([
            f"{lab}\nHR {r['hr']:.2f} ({r['hr_low']:.2f}–{r['hr_high']:.2f}), p={r['p']:.3g}"
            for lab, r in forest_items
        ])
        ax.set_xlabel("HR per +1SD (RT+ PFS, MV)")
        ax.set_title("Compartment state vs abundance")
        fig.tight_layout()
        fig.savefig(FIG / "4_state_vs_abundance.png", dpi=150, bbox_inches="tight")
        plt.close(fig)

    def mv_of(col: str):
        return pick(f"4.1 RT+ multivariable | {col}", col) or pick(f"4.S RT+ multivariable | {col}", col)

    endo_r, endo_a = mv_of(CONFIG["COL_ENDO"]), mv_of(CONFIG["COL_ENDO_AB"])
    caf_r, caf_a = mv_of(CONFIG["COL_CAF"]), mv_of(CONFIG["COL_CAF_AB"])

    def _sig_gt1(r):
        return bool(r and np.isfinite(r.get("hr", np.nan)) and r["hr"] > 1 and r.get("p", 1) < 0.05)

    def _hr(r):
        return float(r["hr"]) if r and np.isfinite(r.get("hr", np.nan)) else np.nan

    # 情形 A: response MV HR>1 & p<0.05 AND response HR clearly > same-compartment abundance HR
    case_a = False
    case_bits = []
    for name, rr, aa in [("Endo", endo_r, endo_a), ("CAF", caf_r, caf_a)]:
        if _sig_gt1(rr) and np.isfinite(_hr(aa)) and _hr(rr) > _hr(aa) * 1.05:
            case_a = True
            case_bits.append(f"{name}: response HR={_hr(rr):.2f} > abundance HR={_hr(aa):.2f} (sig)")
        elif _sig_gt1(rr) and (aa is None or not np.isfinite(_hr(aa)) or not _sig_gt1(aa)):
            # response sig, abundance NS / missing → still supports state≫abundance
            case_a = True
            case_bits.append(f"{name}: response sig HR={_hr(rr):.2f}; abundance NS/NA")
        else:
            case_bits.append(
                f"{name}: response={fmt_hr(rr)}; abundance={fmt_hr(aa)}"
            )
    judgment = (
        "情形 A：状态≫丰度中心叙事复现"
        if case_a else
        "情形 B：中心叙事未复现（应答 NS 或与丰度无区别）— 不得调参重试，待人工决策"
    )

    endo_txt = fmt_hr(endo_r)
    caf_txt = fmt_hr(caf_r)
    endo_ab_txt = fmt_hr(endo_a)
    caf_ab_txt = fmt_hr(caf_a)

    summary = f"""
【Task 4 Methods/Results 中文小结】
在 TCGA-CESC RT+ 亚组（n={len(rt)}，PFS 事件={int(rt[CONFIG['COL_PFS_E']].sum())}）中，
对锁定的 z_TGFB（per-1SD）完成完整多变量 Cox（校正分期 early/advanced、年龄 perSD、组织学 SCC vs 非SCC）：
单变量 {fmt_hr(uni)}；多变量 {fmt_hr(mv)}。
SCC-only 敏感性：{fmt_hr(scc_r)}。
比例风险（Schoenfeld）z_TGFB 的 PH p={ph_p if ph_p==ph_p else 'NA'}。
内部验证：表观 c={boot['c_apparent']:.3f}，bootstrap optimism 校正 c={boot['c_optimism_corrected']:.3f}（B={boot['B']}），
5 折 CV c={boot['c_cv5_mean']:.3f}；EPV={boot['EPV']:.2f}（{epv_note}）。
竞争风险：远处进展分型依赖 GDC NTE，分型事件稀疏，报告 cause-specific Cox + CIF，Fine-Gray 未作为主结果。
区画重建：Endo_response MV {endo_txt}；CAF_response MV {caf_txt}；
丰度对照 Endo_abundance MV {endo_ab_txt}；CAF_abundance MV {caf_ab_txt}。
判定：{judgment}。细节：{'; '.join(case_bits)}。
"""
    print(summary)
    (OUT / "task4_summary_zh.txt").write_text(summary.strip() + "\n", encoding="utf-8")
    if todos:
        (OUT / "task4_TODO.md").write_text("\n".join(todos) + "\n", encoding="utf-8")
    elif (OUT / "task4_TODO.md").exists():
        (OUT / "task4_TODO.md").unlink()
    (OUT / "task4_case_judgment.txt").write_text(
        judgment + "\n" + "\n".join(case_bits) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
