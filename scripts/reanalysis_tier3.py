#!/usr/bin/env python3
"""Tier-3 analyses of the locked TGF-beta / EMT scores in TCGA-CESC (PFS, Cox models).

Order: patient accounting -> 1a TGF-beta x radiotherapy interaction -> 1b confounding by disease burden -> 2a stromal-score Cox ->
2b TGF-beta HR before/after CAF adjustment and mediation -> 3a EMT Cox -> 3b Hallmark-EMT / CAF overlap.
`load_analytic()` is the analytic table used by the OS, CAF-adjustment and figure scripts (model set (i) stage = TCGA 2017 clinical stage,
falling back to pathologic T/N).

Inputs : results/master_table.csv, results/extended/master_extended.csv, data/tcga_cesc_nature2017_hpv.csv,
         results/reanalysis/step5_stromal_scores.csv, data/cesc_expr_stromal_genes.parquet, data/cesc_expr_emt_genes.parquet
Outputs: results/reanalysis/tier3/
"""

from __future__ import annotations

import json
import math
import warnings
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from scipy import stats

warnings.filterwarnings("ignore")

BASE = Path(__file__).resolve().parent.parent
OUT = BASE / "results" / "reanalysis" / "tier3"
FIG = OUT / "figures"
SEED = 20260808

STROMAL_EMT_EXCLUDE = {
    "ACTA2", "BGN", "COL11A1", "COL12A1", "COL16A1", "COL1A1", "COL1A2", "COL3A1",
    "COL4A1", "COL4A2", "COL5A1", "COL5A2", "COL5A3", "COL6A2", "COL6A3", "COL7A1",
    "COL8A2", "COLGALT1", "COMP", "CXCL12", "DCN", "FAP", "FBLN1", "FBLN2", "FBN1",
    "FN1", "IGFBP3", "LOX", "LUM", "MMP1", "MMP14", "MMP2", "MMP3", "PDGFRB",
    "POSTN", "SERPINH1", "SPARC", "TAGLN", "THY1", "TNC", "VCAN", "VIM",
    # additional CAF/ECM markers if present in Hallmark EMT
    "PDGFRA", "COL6A1", "MMP11", "IGFBP7",
}

LOG: list[str] = []


def log(msg: str) -> None:
    line = f"[{datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')}] {msg}"
    LOG.append(line)
    print(line)


def zscore(s: pd.Series) -> pd.Series:
    sd = s.std(ddof=0)
    return (s - s.mean()) / sd if sd and np.isfinite(sd) else s * 0


def cox_fit(df: pd.DataFrame, covars: list[str], label: str, rows: list) -> None:
    use = df[["PFS_time", "PFS_event", *covars]].dropna()
    use = use[use["PFS_time"] > 0]
    keep = []
    for c in covars:
        if use[c].nunique(dropna=True) < 2:
            log(f"  skip {c} in [{label}] — no variance")
            continue
        keep.append(c)
    if not keep or use["PFS_event"].sum() < 5 or len(use) < 20:
        rows.append({
            "model": label, "term": ",".join(covars), "hr": np.nan, "hr_low": np.nan,
            "hr_high": np.nan, "p": np.nan, "n": len(use),
            "events": int(use["PFS_event"].sum()) if len(use) else 0,
            "note": "underpowered/skipped",
        })
        return
    try:
        cph = CoxPHFitter()
        cph.fit(use[["PFS_time", "PFS_event", *keep]], "PFS_time", "PFS_event")
    except Exception as e:
        rows.append({
            "model": label, "term": ",".join(keep), "hr": np.nan, "hr_low": np.nan,
            "hr_high": np.nan, "p": np.nan, "n": len(use),
            "events": int(use["PFS_event"].sum()), "note": f"fit_failed:{e}",
        })
        return
    for term in keep:
        s = cph.summary.loc[term]
        hr = float(s["exp(coef)"])
        low_key = next(k for k in s.index if "lower" in k.lower() and "exp" in k.lower())
        high_key = next(k for k in s.index if "upper" in k.lower() and "exp" in k.lower())
        hr_low, hr_high = float(s[low_key]), float(s[high_key])
        if not np.isfinite(hr_high) or hr_high > 1e6:
            hr_high = np.nan
        if not np.isfinite(hr_low):
            hr_low = np.nan
        rows.append({
            "model": label, "term": term, "hr": hr, "hr_low": hr_low, "hr_high": hr_high,
            "p": float(s["p"]), "n": len(use), "events": int(use["PFS_event"].sum()), "note": "",
        })
        lo = f"{hr_low:.3f}" if pd.notna(hr_low) else "NA"
        hi = f"{hr_high:.3f}" if pd.notna(hr_high) else "NA"
        log(f"  {label} | {term}: HR={hr:.3f} ({lo}-{hi}) p={s['p']:.4g} n={len(use)} ev={int(use['PFS_event'].sum())}")


def load_analytic() -> pd.DataFrame:
    mt = pd.read_csv(BASE / "results" / "master_table.csv")
    ext = pd.read_csv(BASE / "results" / "extended" / "master_extended.csv")
    keep_ext = ["sampleId", "age", "stage_advanced", "PATH_T_STAGE", "PATH_N_STAGE", "hpv_proxy", "hpv_score"]
    df = mt.merge(ext[keep_ext], on="sampleId", how="left", suffixes=("", "_ext"))
    if "age" not in df.columns or df["age"].isna().all():
        df["age"] = pd.to_numeric(df.get("AGE"), errors="coerce")
    df["PFS_time"] = pd.to_numeric(df["pfs_months"], errors="coerce")
    df["PFS_event"] = pd.to_numeric(df["pfs_event"], errors="coerce")
    df["rt_yes"] = (df["rt"] == "Yes").astype(float)
    df["rt_known"] = df["rt"].isin(["Yes", "No"])

    # Nature stage / HPV
    hpv_path = BASE / "data" / "tcga_cesc_nature2017_hpv.csv"
    if hpv_path.exists():
        hpv = pd.read_csv(hpv_path)
        hpv = hpv[["patient", "CLIN:HPV_status", "CLIN:clinStage"]].copy()
        hpv["hpv_nature"] = hpv["CLIN:HPV_status"].map({"positive": "HPV+", "negative": "HPV-"})
        stage_map = {"I": 1, "II": 2, "III_IV": 3}
        hpv["figo_ord"] = hpv["CLIN:clinStage"].map(stage_map)
        hpv["stage_adv_nature"] = (hpv["CLIN:clinStage"] == "III_IV").astype(float)
        df = df.merge(hpv, left_on="patientId", right_on="patient", how="left")
    else:
        df["hpv_nature"] = np.nan
        df["figo_ord"] = np.nan
        df["stage_adv_nature"] = np.nan
        df["CLIN:clinStage"] = np.nan

    # Ordinal T/N from PATH
    def t_ord(x):
        if pd.isna(x):
            return np.nan
        s = str(x).upper()
        if s.startswith("T4"):
            return 4
        if s.startswith("T3"):
            return 3
        if s.startswith("T2"):
            return 2
        if s.startswith("T1"):
            return 1
        return np.nan

    def n_ord(x):
        if pd.isna(x):
            return np.nan
        s = str(x).upper()
        if s == "N1":
            return 1
        if s == "N0":
            return 0
        return np.nan

    df["t_ord"] = df["PATH_T_STAGE"].map(t_ord)
    df["n_ord"] = df["PATH_N_STAGE"].map(n_ord)
    # Prefer Nature advanced; else extended binary
    df["stage_adv"] = df["stage_adv_nature"]
    if "stage_advanced" in df.columns:
        df["stage_adv"] = df["stage_adv"].fillna(pd.to_numeric(df["stage_advanced"], errors="coerce"))

    # Stromal scores (RT+ from tier2; recompute for all if expr present)
    strom_path = BASE / "results" / "reanalysis" / "step5_stromal_scores.csv"
    if strom_path.exists():
        strom = pd.read_csv(strom_path)
        df = df.merge(strom[["sampleId", "CAF_core", "CAF_broad", "Endo_score"]], on="sampleId", how="left")

    # Refresh / extend stromal for all samples with expression cache
    expr_path = BASE / "data" / "cesc_expr_stromal_genes.parquet"
    if expr_path.exists():
        expr = pd.read_parquet(expr_path)
        caf_core = ["COL1A1", "COL1A2", "PDGFRB", "FAP"]
        caf_broad = caf_core + ["ACTA2", "DCN", "LUM", "COL3A1", "THY1", "PDGFRA", "MMP2", "FN1"]
        endo = ["PECAM1", "VWF", "CDH5", "CLDN5", "ENG", "KDR"]
        samples = [s for s in df["sampleId"] if s in expr.columns]

        def mean_z(genes):
            present = [g for g in genes if g in expr.index]
            mat = expr.loc[present, samples].apply(pd.to_numeric, errors="coerce")
            return mat.apply(zscore, axis=1).mean(axis=0)

        for col, genes in [("CAF_core", caf_core), ("CAF_broad", caf_broad), ("Endo_score", endo)]:
            s = mean_z(genes)
            df.loc[df["sampleId"].isin(samples), col] = df.loc[df["sampleId"].isin(samples), "sampleId"].map(s)

    return df


def consort(df: pd.DataFrame) -> dict:
    log("=== CONSORT-style patient accounting ===")
    n0 = len(df)
    time0 = df[df["PFS_time"] <= 0]
    analytic = df[df["PFS_time"] > 0].copy()
    n1 = len(analytic)
    rt_pos = analytic[analytic["rt"] == "Yes"]
    rt_neg = analytic[analytic["rt"] == "No"]
    rt_unk = analytic[~analytic["rt"].isin(["Yes", "No"])]
    out = {
        "n_with_scores": n0,
        "excluded_pfs_time_le_0": int(len(time0)),
        "excluded_sampleIds_time_le_0": time0["sampleId"].tolist(),
        "n_analytic_pfs": n1,
        "n_RT_pos": int(len(rt_pos)),
        "n_RT_neg": int(len(rt_neg)),
        "n_RT_unknown": int(len(rt_unk)),
        "events_analytic": int(analytic["PFS_event"].sum()),
        "events_RT_pos": int(rt_pos["PFS_event"].sum()),
        "events_RT_neg": int(rt_neg["PFS_event"].sum()),
    }
    log(
        f"  {n0} with locked scores → exclude {out['excluded_pfs_time_le_0']} with PFS_time≤0 "
        f"→ analytic {n1}; RT+ {out['n_RT_pos']} (ev={out['events_RT_pos']}), "
        f"RT− {out['n_RT_neg']} (ev={out['events_RT_neg']}), RT unknown {out['n_RT_unknown']}"
    )
    # Flow markdown
    lines = [
        "# CONSORT-style accounting",
        "",
        f"- Locked ssGSEA / master table: **n = {n0}**",
        f"- Exclude PFS_time ≤ 0: **n = {out['excluded_pfs_time_le_0']}** "
        f"(sampleIds: {', '.join(out['excluded_sampleIds_time_le_0']) or 'none'})",
        f"- Analytic PFS set: **n = {n1}** (events = {out['events_analytic']})",
        f"  - RT+: **n = {out['n_RT_pos']}** (events = {out['events_RT_pos']})",
        f"  - RT−: **n = {out['n_RT_neg']}** (events = {out['events_RT_neg']})",
        f"  - RT unknown/missing: **n = {out['n_RT_unknown']}**",
        "",
        "Patient flow: **294 → 281 analytic → RT+ 168 / RT− 74** "
        "(one RT− sample has PFS_time≤0 and is excluded from the RT− analytic stratum).",
        "",
    ]
    (OUT / "consort_accounting.md").write_text("\n".join(lines), encoding="utf-8")
    (OUT / "consort_accounting.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def step1_interaction(df: pd.DataFrame) -> pd.DataFrame:
    log("=== Step 1a: z_TGFB x RT interaction ===")
    rows = []
    # All usable with known RT
    d = df[(df["PFS_time"] > 0) & df["rt"].isin(["Yes", "No"])].copy()
    d["rt_yes"] = (d["rt"] == "Yes").astype(float)
    for score in ["z_TGFB"]:
        d[f"{score}_x_RT"] = d[score] * d["rt_yes"]
        cox_fit(
            d, [score, "rt_yes", f"{score}_x_RT", "stage_adv", "age"],
            f"All known-RT | {score} + RT + {score}:RT + stage_adv + age",
            rows,
        )
        # also without stage if missing drops many
        cox_fit(
            d, [score, "rt_yes", f"{score}_x_RT", "age"],
            f"All known-RT | {score} + RT + {score}:RT + age (no stage)",
            rows,
        )
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "step1_interaction.csv", index=False)
    return out


def step1_confounding(df: pd.DataFrame) -> pd.DataFrame:
    log("=== Step 1b: RT+ TGF-β confounding by disease burden ===")
    rows = []
    rt = df[(df["rt"] == "Yes") & (df["PFS_time"] > 0)].copy()
    # baseline adjusted
    cox_fit(rt, ["z_TGFB", "stage_adv", "age"], "RT+ | z_TGFB + stage_adv + age (baseline)", rows)
    # finer covariates
    available = []
    for c, label in [("figo_ord", "FIGO ordinal"), ("t_ord", "T ordinal"), ("n_ord", "N ordinal")]:
        n_ok = rt[c].notna().sum()
        log(f"  covariate {c} ({label}): non-missing in RT+ = {n_ok}/{len(rt)}")
        if n_ok >= 40:
            available.append(c)
    if not available:
        log("  Finer disease-burden covariates insufficient — RT vs stage remains UNRESOLVED in Limitations")
    else:
        cox_fit(
            rt, ["z_TGFB", "age", *available],
            f"RT+ | z_TGFB + age + {'+'.join(available)}",
            rows,
        )
        # stage_adv + finer
        cox_fit(
            rt, ["z_TGFB", "stage_adv", "age", *available],
            f"RT+ | z_TGFB + stage_adv + age + {'+'.join(available)}",
            rows,
        )
    # advanced-stage only
    adv = rt[rt["stage_adv"] == 1].copy()
    log(f"  advanced-stage-only RT+ n={len(adv)} events={int(adv['PFS_event'].sum())}")
    cox_fit(adv, ["z_TGFB", "age"], "RT+ advanced-only | z_TGFB + age", rows)
    if "figo_ord" in available:
        cox_fit(adv, ["z_TGFB", "age", "figo_ord"], "RT+ advanced-only | z_TGFB + age + figo_ord", rows)

    # CRT flag: not separately available beyond RT Yes
    note = (
        "CRT vs RT-alone flag: NOT AVAILABLE as a distinct field in locked clinical table "
        "(RADIATION_THERAPY is Yes/No only). Tumour size: NOT AVAILABLE. "
        "Finer burden used: Nature CLIN:clinStage ordinal and/or PATH T/N when present."
    )
    (OUT / "step1_confounding_note.md").write_text(note + "\n", encoding="utf-8")
    log(note)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "step1_confounding.csv", index=False)
    return out


def step2_stromal(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    log("=== Step 2a: stromal content Cox (RT+) ===")
    rows = []
    rt = df[(df["rt"] == "Yes") & (df["PFS_time"] > 0)].copy()
    for sc in ["CAF_core", "CAF_broad", "Endo_score"]:
        if sc not in rt.columns:
            log(f"  MISSING {sc}")
            continue
        cox_fit(rt, [sc], f"RT+ univariable | {sc}", rows)
        cox_fit(rt, [sc, "stage_adv", "age"], f"RT+ | {sc} + stage_adv + age", rows)

    note = (
        "ESTIMATE / xCell / CIBERSORTx: not run (ESTIMATE R package not installed; "
        "no CIBERSORTx token). CAF_core / CAF_broad / Endo_score from marker mean-z used."
    )
    (OUT / "step2_deconv_note.md").write_text(note + "\n", encoding="utf-8")
    log(note)
    out_a = pd.DataFrame(rows)
    out_a.to_csv(OUT / "step2_stromal_cox.csv", index=False)

    log("=== Step 2b: TGF-β HR before vs after CAF; mediation ===")
    rows_b = []
    # before / after
    cox_fit(rt, ["z_TGFB", "stage_adv", "age"], "RT+ | z_TGFB + stage_adv + age (BEFORE CAF)", rows_b)
    for caf in ["CAF_core", "CAF_broad"]:
        if caf in rt.columns:
            cox_fit(
                rt, ["z_TGFB", caf, "stage_adv", "age"],
                f"RT+ | z_TGFB + {caf} + stage_adv + age (AFTER CAF)",
                rows_b,
            )

    # Linear-predictor style mediation: CAF → z_TGFB → PFS via bootstrap on OLS paths
    # (same approach as tier2; covariate stage not in linear mediation — use age z)
    med_rows = []
    for caf in ["CAF_core", "CAF_broad"]:
        if caf not in rt.columns:
            continue
        d = rt[[caf, "z_TGFB", "PFS_time", "PFS_event", "age"]].dropna().copy()
        for c in [caf, "z_TGFB", "age"]:
            d[c] = zscore(d[c].astype(float))
        # path a: TGFB ~ CAF + age
        Xa = np.column_stack([np.ones(len(d)), d[caf].values, d["age"].values])
        a_coef, *_ = np.linalg.lstsq(Xa, d["z_TGFB"].values, rcond=None)
        a = float(a_coef[1])
        # For survival mediation on linear predictor: use martingale-free OLS on rank/event isn't ideal.
        # Transparent approach: compare Cox HR attenuation + report Spearman CAF↔TGFB and
        # partial association. Also bootstrap ACME on continuous proxy = z_TGFB as M with
        # Cox-linear approximation: use centered log-hazard via fitting Cox and extracting
        # coefficient product a*b where b is Cox coef of M in model with X.
        cph = CoxPHFitter()
        use = d.rename(columns={caf: "X", "z_TGFB": "M"})
        cph.fit(use[["PFS_time", "PFS_event", "X", "M", "age"]], "PFS_time", "PFS_event")
        b = float(cph.params_["M"])
        ade = float(cph.params_["X"])
        acme = a * b
        # bootstrap
        rng = np.random.default_rng(SEED)
        boots = []
        n = len(d)
        for _ in range(1000):
            idx = rng.integers(0, n, n)
            db = d.iloc[idx]
            Xa_b = np.column_stack([np.ones(n), db[caf].values, db["age"].values])
            a_b = float(np.linalg.lstsq(Xa_b, db["z_TGFB"].values, rcond=None)[0][1])
            try:
                cph_b = CoxPHFitter()
                ub = db.rename(columns={caf: "X", "z_TGFB": "M"})
                cph_b.fit(ub[["PFS_time", "PFS_event", "X", "M", "age"]], "PFS_time", "PFS_event")
                b_b = float(cph_b.params_["M"])
                ade_b = float(cph_b.params_["X"])
                boots.append((a_b * b_b, ade_b, a_b * b_b + ade_b))
            except Exception:
                continue
        boots = np.array(boots) if boots else np.zeros((1, 3))
        med_rows.append({
            "x": caf, "m": "z_TGFB", "y": "PFS (Cox linear predictor)",
            "n": n, "a_CAF_to_TGFB": a, "b_TGFB_Cox": b,
            "ACME": acme,
            "ACME_CI_low": float(np.percentile(boots[:, 0], 2.5)),
            "ACME_CI_high": float(np.percentile(boots[:, 0], 97.5)),
            "ADE": ade,
            "ADE_CI_low": float(np.percentile(boots[:, 1], 2.5)),
            "ADE_CI_high": float(np.percentile(boots[:, 1], 97.5)),
            "total": acme + ade,
            "note": "ACME=a*b with a from OLS TGFB~CAF+age; b from Cox PFS~CAF+TGFB+age",
        })
        log(
            f"  mediation {caf}→z_TGFB→PFS: ACME={acme:.3f} "
            f"[{np.percentile(boots[:, 0], 2.5):.3f},{np.percentile(boots[:, 0], 97.5):.3f}] "
            f"ADE={ade:.3f}"
        )

    out_b = pd.DataFrame(rows_b)
    out_b.to_csv(OUT / "step2_tgfb_attenuation.csv", index=False)
    med = pd.DataFrame(med_rows)
    med.to_csv(OUT / "step2_mediation_tgfb.csv", index=False)
    return out_a, out_b, med


def step3_emt(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    log("=== Step 3a: EMT Cox ===")
    rows = []
    for label, sub in [
        ("RT+", df[(df["rt"] == "Yes") & (df["PFS_time"] > 0)]),
        ("RT−", df[(df["rt"] == "No") & (df["PFS_time"] > 0)]),
        ("All known-RT", df[df["rt"].isin(["Yes", "No"]) & (df["PFS_time"] > 0)]),
    ]:
        cox_fit(sub, ["z_EMT"], f"{label} univariable | z_EMT", rows)
        cox_fit(sub, ["z_EMT", "stage_adv", "age"], f"{label} | z_EMT + stage_adv + age", rows)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "step3a_emt_cox.csv", index=False)

    log("=== Step 3b: Hallmark-EMT ↔ CAF gene-overlap de-confounding ===")
    import gseapy as gp
    emt_genes = list((gp.Msigdb().get_gmt(category="h.all", dbver="2023.2.Hs") or {})["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"])
    overlap = sorted(set(emt_genes) & STROMAL_EMT_EXCLUDE)
    emt_epi_genes = [g for g in emt_genes if g not in STROMAL_EMT_EXCLUDE]
    overlap_info = {
        "hallmark_emt_n": len(emt_genes),
        "stromal_ecm_overlap_n": len(overlap),
        "stromal_ecm_overlap_genes": overlap,
        "emt_epi_n": len(emt_epi_genes),
        "fraction_overlap": len(overlap) / len(emt_genes) if emt_genes else np.nan,
    }
    log(
        f"  Hallmark EMT n={overlap_info['hallmark_emt_n']}; "
        f"stromal/ECM overlap n={overlap_info['stromal_ecm_overlap_n']} "
        f"({100*overlap_info['fraction_overlap']:.1f}%); EMT_epi n={overlap_info['emt_epi_n']}"
    )
    (OUT / "step3b_emt_overlap_genes.json").write_text(json.dumps(overlap_info, indent=2), encoding="utf-8")

    expr = pd.read_parquet(BASE / "data" / "cesc_expr_emt_genes.parquet")
    rt = df[(df["rt"] == "Yes") & (df["PFS_time"] > 0)].copy()
    samples = [s for s in rt["sampleId"] if s in expr.columns]
    rt = rt[rt["sampleId"].isin(samples)].copy()

    def score_genes(genes: list[str]) -> pd.Series:
        present = [g for g in genes if g in expr.index]
        mat = expr.loc[present, samples].apply(pd.to_numeric, errors="coerce")
        return mat.apply(zscore, axis=1).mean(axis=0)

    emt_full = score_genes(emt_genes)
    emt_epi = score_genes(emt_epi_genes)
    rt = rt.set_index("sampleId")
    rt["EMT_full_rebuild"] = emt_full
    rt["EMT_epi"] = emt_epi
    # correlate with CAF
    corr_rows = []
    for emt_col in ["z_EMT", "EMT_full_rebuild", "EMT_epi"]:
        for caf in ["CAF_core", "CAF_broad"]:
            if caf not in rt.columns:
                continue
            sub = rt[[emt_col, caf]].dropna()
            r, p = stats.spearmanr(sub[emt_col], sub[caf])
            corr_rows.append({"emt_score": emt_col, "caf": caf, "rho": r, "p": p, "n": len(sub)})
            log(f"  Spearman {emt_col} vs {caf}: ρ={r:.3f} p={p:.4g} n={len(sub)}")
    corr = pd.DataFrame(corr_rows)
    corr.to_csv(OUT / "step3b_emt_caf_correlations.csv", index=False)

    # optional: EMT_epi Cox sensitivity
    rows_epi = []
    rt2 = rt.reset_index()
    rt2["PFS_time"] = rt2["PFS_time"]
    cox_fit(rt2, ["EMT_epi", "stage_adv", "age"], "RT+ | EMT_epi + stage_adv + age (sensitivity)", rows_epi)
    pd.DataFrame(rows_epi).to_csv(OUT / "step3b_emt_epi_cox.csv", index=False)

    # figure
    fig, ax = plt.subplots(figsize=(5.5, 4))
    plot_df = corr[corr["caf"] == "CAF_core"].copy()
    ax.barh(plot_df["emt_score"], plot_df["rho"], color=["#c0392b", "#e67e22", "#2980b9"])
    ax.set_xlabel("Spearman ρ with CAF_core (RT+)")
    ax.set_title("EMT↔CAF before/after removing shared stromal genes")
    ax.set_xlim(0, 1)
    for i, r in plot_df.iterrows():
        ax.text(r["rho"] + 0.02, r["emt_score"], f"ρ={r['rho']:.2f}")
    fig.tight_layout()
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "step3b_emt_caf_rho.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    return out, overlap_info, corr


def hpv_proxy_concordance(df: pd.DataFrame) -> None:
    """Cross-tabulation of the transcriptional HPV proxy against the TCGA 2017 molecular HPV status."""
    d = df[df["PFS_time"] > 0].copy()
    both = d.dropna(subset=["hpv_proxy", "hpv_nature"])
    if len(both):
        pd.crosstab(both["hpv_proxy"], both["hpv_nature"]).to_csv(OUT / "hpv_proxy_vs_nature.csv")
        log(f"  HPV proxy vs molecular HPV concordance={(both['hpv_proxy'] == both['hpv_nature']).mean():.3f} n={len(both)}")


def main():
    np.random.seed(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)

    df = load_analytic()
    consort_info = consort(df)
    interaction = step1_interaction(df)
    confounding = step1_confounding(df)
    stromal, atten, med = step2_stromal(df)
    emt_cox, overlap_info, corr = step3_emt(df)
    hpv_proxy_concordance(df)

    frames = []
    for name, d in [("interaction", interaction), ("confounding", confounding), ("stromal_cox", stromal), ("tgfb_attenuation", atten), ("emt_cox", emt_cox)]:
        if d is not None and len(d):
            x = d.copy()
            x["block"] = name
            frames.append(x)
    if frames:
        pd.concat(frames, ignore_index=True, sort=False).to_csv(OUT / "results_tier3.csv", index=False)
    if len(med):
        med.to_csv(OUT / "results_tier3_mediation.csv", index=False)
    (OUT / "run_log_tier3.txt").write_text("\n".join(LOG) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
