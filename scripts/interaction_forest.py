#!/usr/bin/env python3
"""Task 2 — TGF-β × RT interaction (prognostic vs predictive framing)."""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rigor_common import (  # noqa: E402
    CONFIG,
    FIG,
    OUT,
    SEED,
    cox_table,
    fmt_hr,
    load_master,
)

np.random.seed(SEED)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    df = load_master()
    d = df[df[CONFIG["COL_RT"]].isin([0, 1])].copy()
    d["z_TGFB_x_RT"] = d[CONFIG["COL_TGFB"]] * d[CONFIG["COL_RT"]]

    rows = []
    # 2.1 interaction
    rows += cox_table(
        d,
        [CONFIG["COL_TGFB"], CONFIG["COL_RT"], "z_TGFB_x_RT",
         CONFIG["COL_STAGE"], "AGE_perSD", CONFIG["COL_HISTO"]],
        "2.1 Full-cohort interaction MV",
    )
    # also age+stage without histo if drops too many
    rows += cox_table(
        d,
        [CONFIG["COL_TGFB"], CONFIG["COL_RT"], "z_TGFB_x_RT",
         CONFIG["COL_STAGE"], "AGE_perSD"],
        "2.1 Full-cohort interaction (no histology)",
    )

    # 2.2 subgroup
    for rt_val, lab in [(1, "RT+"), (0, "RT−")]:
        sub = d[d[CONFIG["COL_RT"]] == rt_val]
        rows += cox_table(
            sub,
            [CONFIG["COL_TGFB"], CONFIG["COL_STAGE"], "AGE_perSD", CONFIG["COL_HISTO"]],
            f"2.2 {lab} MV",
        )
        rows += cox_table(
            sub,
            [CONFIG["COL_TGFB"], CONFIG["COL_STAGE"], "AGE_perSD"],
            f"2.2 {lab} MV (no histology)",
        )

    out = pd.DataFrame(rows)
    out.to_csv(OUT / "task2_interaction.csv", index=False)

    def get(model, term):
        sub = out[(out["model"] == model) & (out["term"] == term)]
        return sub.iloc[0].to_dict() if len(sub) and pd.notna(sub.iloc[0]["hr"]) else None

    inter = get("2.1 Full-cohort interaction MV", "z_TGFB_x_RT")
    if inter is None:
        inter = get("2.1 Full-cohort interaction (no histology)", "z_TGFB_x_RT")
    rt_p = get("2.2 RT+ MV", "z_TGFB") or get("2.2 RT+ MV (no histology)", "z_TGFB")
    rt_n = get("2.2 RT− MV", "z_TGFB") or get("2.2 RT− MV (no histology)", "z_TGFB")

    # 2.3 forest
    fig, ax = plt.subplots(figsize=(6, 2.8))
    ylabels, hrs, los, his, ps = [], [], [], [], []
    for lab, r in [("RT+", rt_p), ("RT−", rt_n)]:
        if r is None:
            continue
        ylabels.append(lab)
        hrs.append(r["hr"])
        los.append(r["hr_low"])
        his.append(r["hr_high"])
        ps.append(r["p"])
    ys = np.arange(len(ylabels))[::-1]
    ax.errorbar(hrs, ys, xerr=[np.array(hrs) - np.array(los), np.array(his) - np.array(hrs)],
                fmt="o", color="#2c3e50", capsize=4)
    ax.axvline(1.0, color="gray", ls="--", lw=1)
    ax.set_yticks(ys)
    ax.set_yticklabels(ylabels)
    ax.set_xlabel("z_TGFB HR per +1SD (PFS)")
    ip = inter["p"] if inter else np.nan
    ax.set_title(f"TGF-β subgroup HR (interaction p={ip:.3g})" if ip == ip else "TGF-β subgroup HR")
    fig.tight_layout()
    fig.savefig(FIG / "2_forest_interaction.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    sig = bool(inter and inter["p"] < 0.05)
    if sig:
        conclusion = (
            "交互项显著：可谨慎讨论治疗效应修饰，但仍避免“predicts radiosensitivity / RT sensitivity”措辞；"
            "表述为治疗分层下的效应异质性。"
        )
    else:
        conclusion = (
            "未见显著治疗交互，且交互检验效能受事件数限制，故 z_TGFB 定位为 "
            "**RT+ 亚组内的预后因子**，非已证实的预测因子。"
        )

    summary = f"""
【Task 2 Methods/Results 中文小结】
全队列（已知 RT 状态）拟合 Surv(PFS) ~ z_TGFB × RT + stage + AGE + histology。
交互项：{fmt_hr(inter)}。
亚组：RT+ {fmt_hr(rt_p)}；RT− {fmt_hr(rt_n)}。
结论：{conclusion}
禁止用语：predicts radiosensitivity / RT sensitivity。
"""
    print(summary)
    (OUT / "task2_summary_zh.txt").write_text(summary.strip() + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
