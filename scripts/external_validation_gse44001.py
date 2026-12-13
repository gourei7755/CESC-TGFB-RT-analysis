#!/usr/bin/env python3
"""Task 1 — GSE44001 external DFS validation of z_TGFB (prognostic only)."""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rigor_common import CONFIG, FIG, OUT, SEED, zscore  # noqa: E402

np.random.seed(SEED)


def load_gse44001() -> pd.DataFrame:
    """Prefer existing refinement scores; else rebuild from series matrix if present."""
    path = Path(CONFIG["GSE44001_SCORES"])
    if path.exists():
        df = pd.read_csv(path)
        need = {"z_TGFB", "dfs_months", "dfs_event"}
        if need.issubset(df.columns):
            return df
    # fallback: try geo_screen gene matrix + recompute if available
    gene_mat = Path(__file__).resolve().parent.parent / "data" / "geo_screen" / "GSE44001_gene_matrix.csv"
    meta = Path(__file__).resolve().parent.parent / "data" / "geo_screen" / "GSE44001_sample_meta.csv"
    if gene_mat.exists() and meta.exists():
        # Reuse locked refinement pipeline output is preferred; light recompute via gseapy
        import gseapy as gp
        expr = pd.read_csv(gene_mat, index_col=0)
        meta_df = pd.read_csv(meta)
        # ssGSEA hallmark TGFB
        gs = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human")
        # library key names vary
        key = None
        for k in gs:
            if "TGF" in k.upper() and "BETA" in k.upper():
                key = k
                break
        if key is None:
            raise FileNotFoundError("Hallmark TGF-β gene set not found in gseapy library")
        ssg = gp.ssgsea(data=expr, gene_sets={key: gs[key]}, sample_norm_method="rank",
                        outdir=None, no_plot=True)
        # gseapy API returns res2d
        res = ssg.res2d
        # pivot to sample scores
        if "Name" in res.columns and "NES" in res.columns:
            scores = res.pivot_table(index="Name", columns="Term", values="NES")
            col = scores.columns[0]
            meta_df = meta_df.set_index(meta_df.columns[0])
            # align
            raise NotImplementedError("Prefer precomputed gse44001_ssgsea_scores.csv")
    raise FileNotFoundError(
        f"Missing {path}. Run scripts/run_gse44001_validation.py first or place scores CSV."
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)

    df = load_gse44001().copy()
    df["z_TGFB"] = zscore(df["z_TGFB"])
    df = df.dropna(subset=["z_TGFB", "dfs_months", "dfs_event"])
    df = df[df["dfs_months"] > 0].copy()

    rows = []
    # uni
    use = df[["dfs_months", "dfs_event", "z_TGFB"]].dropna()
    cph = CoxPHFitter()
    cph.fit(use, "dfs_months", "dfs_event")
    s = cph.summary.loc["z_TGFB"]
    rows.append({
        "model": "GSE44001 DFS uni | z_TGFB",
        "term": "z_TGFB",
        "hr": float(s["exp(coef)"]),
        "hr_low": float(s["exp(coef) lower 95%"]),
        "hr_high": float(s["exp(coef) upper 95%"]),
        "p": float(s["p"]),
        "n": len(use),
        "events": int(use["dfs_event"].sum()),
        "c_index": float(cph.concordance_index_),
        "note": "external prognostic validation; NOT RT predictive",
    })

    # stage-adjusted if available
    if "stage_advanced" in df.columns:
        use2 = df[["dfs_months", "dfs_event", "z_TGFB", "stage_advanced"]].dropna()
        if use2["stage_advanced"].nunique() > 1 and len(use2) >= 30:
            cph2 = CoxPHFitter()
            cph2.fit(use2, "dfs_months", "dfs_event")
            s2 = cph2.summary.loc["z_TGFB"]
            rows.append({
                "model": "GSE44001 DFS MV | z_TGFB + stage_advanced",
                "term": "z_TGFB",
                "hr": float(s2["exp(coef)"]),
                "hr_low": float(s2["exp(coef) lower 95%"]),
                "hr_high": float(s2["exp(coef) upper 95%"]),
                "p": float(s2["p"]),
                "n": len(use2),
                "events": int(use2["dfs_event"].sum()),
                "c_index": float(cph2.concordance_index_),
                "note": "",
            })

    out = pd.DataFrame(rows)
    out.to_csv(OUT / "task1_gse44001.csv", index=False)

    # KM
    med = df["z_TGFB"].median()
    df["high"] = (df["z_TGFB"] >= med).astype(int)
    fig, ax = plt.subplots(figsize=(5.5, 4))
    km = KaplanMeierFitter()
    for lab, name in [(0, "z_TGFB low"), (1, "z_TGFB high")]:
        sub = df[df["high"] == lab]
        km.fit(sub["dfs_months"], sub["dfs_event"], label=name)
        km.plot_survival_function(ax=ax)
    a, b = df[df.high == 0], df[df.high == 1]
    lr = logrank_test(a.dfs_months, b.dfs_months, a.dfs_event, b.dfs_event)
    r0 = rows[0]
    ax.set_title(
        f"GSE44001 DFS by z_TGFB median\n"
        f"Cox HR={r0['hr']:.2f} ({r0['hr_low']:.2f}–{r0['hr_high']:.2f}), "
        f"p={r0['p']:.3g}; log-rank p={lr.p_value:.3g}"
    )
    ax.set_xlabel("DFS (months)")
    ax.set_ylabel("Disease-free survival")
    fig.tight_layout()
    fig.savefig(FIG / "1_KM_GSE44001.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    hr, p = r0["hr"], r0["p"]
    if hr > 1 and p < 0.05:
        judge = "外部预后验证方向与 TCGA 一致（HR>1 且显著）——可将主张从纯假说生成上抬一档；仍不能验证 RT 预测。"
    elif hr > 1 and p >= 0.05:
        judge = "外部方向与 TCGA 一致但未达显著——保留 limitation，不作阳性外部验证宣称。"
    else:
        judge = "外部方向不一致或保护性——如实报告并保留 limitation；不作阳性外部验证宣称。"

    summary = f"""
【Task 1 Methods/Results 中文小结】
在独立队列 GSE44001（早期可手术宫颈癌，DFS；非 definitive CRT 队列）上，
对 Hallmark TGF-β ssGSEA 的 z_TGFB（per-1SD）做 DFS Cox：
{rows[0]['model']}: HR {r0['hr']:.2f} (95% CI {r0['hr_low']:.2f}–{r0['hr_high']:.2f}), p={r0['p']:.3g},
n={r0['n']}, events={r0['events']}。中位分层 KM log-rank p={lr.p_value:.3g}。
判定：{judge}
注意：外部只能验预后，不能验 RT 预测；禁止 radiosensitivity 表述。
"""
    print(summary)
    (OUT / "task1_summary_zh.txt").write_text(summary.strip() + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
