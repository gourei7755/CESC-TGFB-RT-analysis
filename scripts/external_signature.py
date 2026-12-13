#!/usr/bin/env python3
"""Task 3 — external signatures (leave-TGF Endo/CAF + pan-F-TBRS).

- leave-TGF: use Endo/CAF_response_noTGF from rtplus_compartment_scores.csv
- pan-F-TBRS: ssGSEA on data/cesc_expr_full.parquet when available (else cBio mean-z fallback)
- Tauriello F-TBRS: skipped unless gene table is present in repo
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rigor_common import (  # noqa: E402
    CONFIG,
    OUT,
    SEED,
    cox_table,
    fmt_hr,
    load_compart,
    load_master,
    zscore,
)

np.random.seed(SEED)

# pan-fibroblast TGF-beta response signature (pan-F-TBRS) of Mariathasan et al., Nature 2018.
PAN_FTBRS = [
    "ACTA2", "ACTG2", "ADAM12", "ADAM19", "CNN1", "COL4A1", "CCN2", "CTPS1", "RFLNB",
    "FSTL3", "HSPB1", "IGFBP3", "JUNB", "LAMA4", "LGALS1", "MAFB", "MYL9", "MYLK",
    "PALLD", "PCOLCE", "POSTN", "PPP1R12A", "SEMA7A", "SH3PXD2A", "TAGLN", "TGFBI",
    "TNS1", "TPM1",
]

API = "https://www.cbioportal.org/api"
TCGA_STUDY = "cesc_tcga_pan_can_atlas_2018"
EXPR_PROFILE = f"{TCGA_STUDY}_rna_seq_v2_mrna_median_Zscores"
SAMPLE_LIST = f"{TCGA_STUDY}_rna_seq_v2_mrna"
CACHE = Path(__file__).resolve().parent.parent / "data" / "cesc_expr_ftbrs_genes.parquet"
TAURIELLO_PATH = Path(__file__).resolve().parent.parent / "data" / "gene_sets" / "tauriello_ftbrs.txt"


def fetch_genes(symbols: list[str]) -> pd.DataFrame:
    if CACHE.exists():
        return pd.read_parquet(CACHE)
    genes = requests.post(
        f"{API}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL&projection=SUMMARY",
        json=symbols, timeout=120,
    ).json()
    gene_map = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in genes}
    entrez = [gene_map[g] for g in symbols if g in gene_map]
    rev = {v: k for k, v in gene_map.items()}
    records = []
    for i in range(0, len(entrez), 40):
        batch = entrez[i:i + 40]
        r = requests.post(
            f"{API}/molecular-profiles/{EXPR_PROFILE}/molecular-data/fetch",
            json={"entrezGeneIds": batch, "sampleListId": SAMPLE_LIST},
            timeout=300,
        )
        r.raise_for_status()
        records.extend(r.json())
    df = pd.DataFrame(records)
    mat = df.pivot_table(index="entrezGeneId", columns="sampleId", values="value", aggfunc="mean")
    mat.index = [rev.get(int(i), str(i)) for i in mat.index]
    mat = mat.loc[~mat.index.duplicated(keep="first")].apply(pd.to_numeric, errors="coerce")
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    mat.to_parquet(CACHE)
    return mat


def mean_z_score(expr: pd.DataFrame, genes: list[str], samples: list[str]) -> pd.Series:
    present = [g for g in genes if g in expr.index]
    if not present:
        return pd.Series(np.nan, index=samples)
    mat = expr.loc[present, samples]
    return mat.apply(zscore, axis=1).mean(axis=0)


def ssgsea_one(expr: pd.DataFrame, name: str, genes: list[str], samples: list[str]) -> tuple[pd.Series, int, str]:
    """Return (score Series indexed by sample, n_present, method_note)."""
    import gseapy as gp

    present = [g for g in genes if g in expr.index]
    if len(present) < 5:
        return pd.Series(np.nan, index=samples), len(present), "ssGSEA_skipped_<5_genes"
    use_cols = [s for s in samples if s in expr.columns]
    res = gp.ssgsea(
        data=expr[use_cols],
        gene_sets={name: present},
        sample_norm_method="rank",
        outdir=None,
        no_plot=True,
        threads=4,
        seed=SEED,
    )
    tab = res.res2d
    val_col = "NES" if "NES" in tab.columns else ("ES" if "ES" in tab.columns else None)
    if val_col is None:
        raise RuntimeError(f"Unexpected ssGSEA columns: {tab.columns.tolist()}")
    piv = tab.pivot_table(index="Name", columns="Term", values=val_col, aggfunc="mean")
    s = piv[name].reindex(samples)
    return s, len(present), "ssGSEA_NES_on_EXPR_FULL"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df0 = load_master()
    df, _ = load_compart(df0)
    rt = df[df[CONFIG["COL_RT"]] == 1].copy()
    rows = []
    todos = []
    scoring_note = ""

    # 3.1 leave-TGF — use precomputed noTGF scores from compartment rebuild
    leave_cols = [
        ("Endo_response_leaveTGF", CONFIG["COL_ENDO_NOTGF"], CONFIG["COL_ENDO"]),
        ("CAF_response_leaveTGF", CONFIG["COL_CAF_NOTGF"], CONFIG["COL_CAF"]),
    ]
    if not Path(CONFIG["COMPART"]).exists():
        todos.append(
            "TODO 3.1: Endo_response/CAF_response gene sets missing; "
            "cannot leave-out HALLMARK_TGF_BETA_SIGNALING genes. Do not invent signatures."
        )
        rows.append({
            "block": "3.1_leave_TGF", "score": "Endo_response_leaveTGF",
            "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": np.nan,
            "n": 0, "events": 0, "rho_zTGFB": np.nan,
            "note": "SKIPPED — COMPART/gene lists missing",
            "model": "skipped", "term": "Endo_response_leaveTGF",
        })
    else:
        for score_lab, col, full_col in leave_cols:
            if col not in rt.columns or rt[col].notna().sum() < 20:
                todos.append(f"TODO 3.1: {col} missing/sparse in COMPART")
                rows.append({
                    "block": "3.1_leave_TGF", "score": score_lab,
                    "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": np.nan,
                    "n": 0, "events": 0, "rho_zTGFB": np.nan,
                    "note": f"SKIPPED — {col} missing",
                    "model": "skipped", "term": score_lab,
                })
                continue
            for model, cov in [
                (f"3.1 RT+ uni | {score_lab}", [col]),
                (f"3.1 RT+ MV | {score_lab}",
                 [col, CONFIG["COL_STAGE"], "AGE_perSD", CONFIG["COL_HISTO"]]),
            ]:
                for r in cox_table(rt, cov, model):
                    if r["term"] != col:
                        continue
                    sub = rt[[col, CONFIG["COL_TGFB"]]].dropna()
                    rho, rp = stats.spearmanr(sub[col], sub[CONFIG["COL_TGFB"]]) if len(sub) > 10 else (np.nan, np.nan)
                    rows.append({
                        "block": "3.1_leave_TGF", "score": score_lab,
                        **{k: r[k] for k in ["hr", "hr_low", "hr_high", "p", "n", "events"]},
                        "rho_zTGFB": rho,
                        "note": f"from {col}; Spearman ρ vs z_TGFB={rho:.3f} (p={rp:.3g})",
                        "model": r["model"], "term": score_lab,
                    })
            # also report full response for paired comparison
            if full_col in rt.columns:
                for r in cox_table(
                    rt,
                    [full_col, CONFIG["COL_STAGE"], "AGE_perSD", CONFIG["COL_HISTO"]],
                    f"3.1 RT+ MV | {full_col} (paired full)",
                ):
                    if r["term"] != full_col:
                        continue
                    rows.append({
                        "block": "3.1_leave_TGF_paired_full", "score": full_col,
                        **{k: r[k] for k in ["hr", "hr_low", "hr_high", "p", "n", "events"]},
                        "rho_zTGFB": np.nan,
                        "note": "paired full response (with TGF genes)",
                        "model": r["model"], "term": full_col,
                    })

    # 3.2 pan-F-TBRS — prefer ssGSEA on full matrix
    try:
        samples = list(rt[CONFIG["COL_ID"]])
        expr_full = Path(CONFIG["EXPR_FULL"])
        if expr_full.exists():
            expr = pd.read_parquet(expr_full)
            score, present_n, scoring_note = ssgsea_one(expr, "pan_FTBRS", PAN_FTBRS, samples)
        else:
            expr = fetch_genes(PAN_FTBRS)
            # align sample ids (cBio may use different barcode style)
            score = mean_z_score(expr, PAN_FTBRS, [s for s in samples if s in expr.columns])
            present_n = sum(1 for g in PAN_FTBRS if g in expr.index)
            scoring_note = "mean_z_cBio_fallback (EXPR_FULL missing)"
            todos.append("TODO 3.2: EXPR_FULL missing — used cBio mean-z fallback")

        rt = rt.set_index(CONFIG["COL_ID"])
        rt["pan_FTBRS"] = score
        rt = rt.reset_index()
        rt["pan_FTBRS"] = zscore(rt["pan_FTBRS"])

        for model, cov in [
            ("3.2 RT+ uni | pan_FTBRS", ["pan_FTBRS"]),
            ("3.2 RT+ MV | pan_FTBRS",
             ["pan_FTBRS", CONFIG["COL_STAGE"], "AGE_perSD", CONFIG["COL_HISTO"]]),
        ]:
            for r in cox_table(rt, cov, model):
                rows.append({
                    "block": "3.2_pan_FTBRS",
                    "score": r["term"] if r["term"] == "pan_FTBRS" else r["term"],
                    **{k: r[k] for k in ["hr", "hr_low", "hr_high", "p", "n", "events"]},
                    "rho_zTGFB": np.nan,
                    "note": r.get("note", "") + f"; genes_present={present_n}/{len(PAN_FTBRS)}; scoring={scoring_note}",
                    "model": r["model"], "term": r["term"],
                })

        sub = rt[["pan_FTBRS", CONFIG["COL_TGFB"]]].dropna()
        rho, p = stats.spearmanr(sub["pan_FTBRS"], sub[CONFIG["COL_TGFB"]])
        rows.append({
            "block": "3.2_correlation", "score": "pan_FTBRS_vs_z_TGFB",
            "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": p,
            "n": len(sub), "events": np.nan, "rho_zTGFB": rho,
            "note": f"Spearman ρ={rho:.3f}; scoring={scoring_note}",
            "model": "Spearman", "term": "rho",
        })
        if CONFIG["COL_ENDO"] in rt.columns:
            sub2 = rt[["pan_FTBRS", CONFIG["COL_ENDO"]]].dropna()
            if len(sub2) > 10:
                rho2, p2 = stats.spearmanr(sub2["pan_FTBRS"], sub2[CONFIG["COL_ENDO"]])
                rows.append({
                    "block": "3.2_correlation", "score": "pan_FTBRS_vs_Endo_response",
                    "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": p2,
                    "n": len(sub2), "events": np.nan, "rho_zTGFB": rho2,
                    "note": f"Spearman ρ={rho2:.3f}", "model": "Spearman", "term": "rho",
                })
        if CONFIG["COL_CAF"] in rt.columns:
            sub3 = rt[["pan_FTBRS", CONFIG["COL_CAF"]]].dropna()
            if len(sub3) > 10:
                rho3, p3 = stats.spearmanr(sub3["pan_FTBRS"], sub3[CONFIG["COL_CAF"]])
                rows.append({
                    "block": "3.2_correlation", "score": "pan_FTBRS_vs_CAF_response",
                    "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": p3,
                    "n": len(sub3), "events": np.nan, "rho_zTGFB": rho3,
                    "note": f"Spearman ρ={rho3:.3f}", "model": "Spearman", "term": "rho",
                })
    except Exception as e:
        todos.append(f"TODO 3.2: F-TBRS fetch/score failed: {e}")
        rows.append({
            "block": "3.2_pan_FTBRS", "score": "pan_FTBRS",
            "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": np.nan,
            "n": 0, "events": 0, "rho_zTGFB": np.nan, "note": f"FAILED:{e}",
            "model": "failed", "term": "pan_FTBRS",
        })

    # Tauriello F-TBRS — gene table not in repo unless provided
    if TAURIELLO_PATH.exists():
        genes = [g.strip() for g in TAURIELLO_PATH.read_text().splitlines() if g.strip() and not g.startswith("#")]
        todos.append(f"Tauriello gene list found ({len(genes)} genes) — scored if EXPR_FULL present")
        # scored only if we already have expr path
        if Path(CONFIG["EXPR_FULL"]).exists() and genes:
            expr = pd.read_parquet(CONFIG["EXPR_FULL"])
            score_t, n_t, note_t = ssgsea_one(expr, "Tauriello_FTBRS", genes, list(rt[CONFIG["COL_ID"]]))
            rt = rt.set_index(CONFIG["COL_ID"])
            rt["Tauriello_FTBRS"] = score_t
            rt = rt.reset_index()
            rt["Tauriello_FTBRS"] = zscore(rt["Tauriello_FTBRS"])
            for model, cov in [
                ("3.2 RT+ uni | Tauriello_FTBRS", ["Tauriello_FTBRS"]),
                ("3.2 RT+ MV | Tauriello_FTBRS",
                 ["Tauriello_FTBRS", CONFIG["COL_STAGE"], "AGE_perSD", CONFIG["COL_HISTO"]]),
            ]:
                for r in cox_table(rt, cov, model):
                    rows.append({
                        "block": "3.2_Tauriello", "score": "Tauriello_FTBRS",
                        **{k: r[k] for k in ["hr", "hr_low", "hr_high", "p", "n", "events"]},
                        "rho_zTGFB": np.nan,
                        "note": f"{note_t}; genes_present={n_t}/{len(genes)}",
                        "model": r["model"], "term": r["term"],
                    })
    else:
        rows.append({
            "block": "3.2_Tauriello", "score": "Tauriello_FTBRS",
            "hr": np.nan, "hr_low": np.nan, "hr_high": np.nan, "p": np.nan,
            "n": 0, "events": 0, "rho_zTGFB": np.nan,
            "note": "SKIPPED — original gene table not retrieved; pan-F-TBRS only",
            "model": "skipped", "term": "Tauriello_FTBRS",
        })
        todos.append("TODO: Tauriello 2018 F-TBRS gene list not retrieved from Supplementary.")

    out = pd.DataFrame(rows)
    out.to_csv(OUT / "task3_external_sig.csv", index=False)
    if todos:
        (OUT / "task3_TODO.md").write_text("\n".join(f"- {t}" for t in todos) + "\n", encoding="utf-8")
    elif (OUT / "task3_TODO.md").exists():
        (OUT / "task3_TODO.md").unlink()

    # leave-TGF judgement
    leave_mv = out[(out["block"] == "3.1_leave_TGF") & (out["model"].str.contains("MV", na=False))]
    leave_bits = []
    leave_any_sig = False
    leave_any_ns = False
    for _, r in leave_mv.iterrows():
        if not np.isfinite(r.get("hr", np.nan)):
            continue
        leave_bits.append(f"{r['score']}: {fmt_hr(r.to_dict())}")
        if r["hr"] > 1 and r["p"] < 0.05:
            leave_any_sig = True
        else:
            leave_any_ns = True
    if leave_any_sig and not leave_any_ns:
        leave_judge = "leave-TGF 仍显著 → 循环性初步缓解"
    elif leave_any_sig and leave_any_ns:
        leave_judge = "leave-TGF 部分仍显著、部分转 NS → 循环性仅部分缓解"
    elif leave_bits:
        leave_judge = "leave-TGF 转 NS → 预后信号依赖 TGF-β 基因，循环性未排除"
    else:
        leave_judge = "leave-TGF 未跑通"

    # pan-F-TBRS judgement
    ft = out[(out["block"] == "3.2_pan_FTBRS") & (out["term"] == "pan_FTBRS") &
             (out["model"].str.contains("MV"))]
    corr = out[out["score"] == "pan_FTBRS_vs_z_TGFB"]
    hr_ok = len(ft) and pd.notna(ft.iloc[0]["hr"]) and ft.iloc[0]["hr"] > 1
    hr_sig = len(ft) and pd.notna(ft.iloc[0]["p"]) and ft.iloc[0]["p"] < 0.05
    rho_ok = len(corr) and pd.notna(corr.iloc[0]["rho_zTGFB"]) and corr.iloc[0]["rho_zTGFB"] > 0
    if hr_ok and hr_sig and rho_ok:
        judge = "循环性质疑化解：独立发表 pan-F-TBRS 复现同向显著预后（HR>1 且 p<0.05、ρ>0）。"
    elif hr_ok and rho_ok:
        judge = (
            "方向一致但 pan-F-TBRS 预后未达显著（HR>1、ρ>0、p≥0.05）："
            "仅弱支持、不可宣称循环性已排除。"
        )
    else:
        judge = "独立签名未支持同向预后；不可宣称循环性已排除。"

    ft_uni = out[(out["term"] == "pan_FTBRS") & (out["model"].str.contains("uni"))]
    leave_txt = "；".join(leave_bits) if leave_bits else "未跑"
    summary = f"""
【Task 3 Methods/Results 中文小结】
3.1 留一去 TGF（Endo/CAF_response_noTGF，ssGSEA 重建）：{leave_txt}。
判定（leave-TGF）：{leave_judge}。
3.2 pan-F-TBRS（Mariathasan 2018 列表；scoring={scoring_note or 'NA'}）：
单变量 {fmt_hr(ft_uni.iloc[0].to_dict() if len(ft_uni) else None)}；
多变量 {fmt_hr(ft.iloc[0].to_dict() if len(ft) else None)}；
与 z_TGFB Spearman ρ={float(corr.iloc[0]['rho_zTGFB']) if len(corr) else float('nan'):.3f}。
判定（外部签名）：{judge}
Tauriello F-TBRS：{'已跑' if TAURIELLO_PATH.exists() else '未取到原文基因表，仅用 pan-F-TBRS'}。
"""
    print(summary)
    for t in todos:
        print(" ", t)
    (OUT / "task3_summary_zh.txt").write_text(summary.strip() + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
