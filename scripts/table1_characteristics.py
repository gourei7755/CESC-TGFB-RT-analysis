#!/usr/bin/env python3
"""Table 1: characteristics of the 281 TCGA-CESC patients with usable PFS data, by radiotherapy status.

Age: median (IQR, 25th-75th percentile); FIGO stage (GDC clinical data) grouped by main stage; histology (GDC diagnosis); PFS events; deaths.
Input : results/rigor/master_rigor.csv
Output: results/analysis/table1_characteristics.csv  (cells formatted as printed in Table 1)
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
d = pd.read_csv(ROOT / "results" / "rigor" / "master_rigor.csv")
d = d[d["pfs_months"] > 0].copy()
d["grp"] = d["rt"].map({"Yes": "RT+", "No": "RT-"}).fillna("RT status unknown")
GROUPS = ["RT+", "RT-", "RT status unknown", "Total"]
d["stage_main"] = d["clinical_stage"].str.extract(r"Stage (IV|III|II|I)")[0].fillna("Not available")
ADENO = ["Endocervical Type of Adenocarcinoma", "Mucinous Adenocarcinoma of Endocervical Type",
         "Endocervical Adenocarcinoma of the Usual Type", "Endometrioid Adenocarcinoma of Endocervix"]
d["histo"] = np.where(d["histologic_diagnosis"] == "Cervical Squamous Cell Carcinoma", "Squamous cell carcinoma",
                     np.where(d["histologic_diagnosis"].isin(ADENO), "Adenocarcinoma",
                              np.where(d["histologic_diagnosis"] == "Adenosquamous", "Adenosquamous carcinoma", "Other")))


def cols(df):
    return {"RT+": df[df.grp == "RT+"], "RT-": df[df.grp == "RT-"], "RT status unknown": df[df.grp == "RT status unknown"], "Total": df}


def npct(sub, n):
    return f"{int(sub)} ({100 * sub / n:.1f})"


rows = []
C = cols(d)
rows.append(["N", *[len(C[g]) for g in GROUPS]])
rows.append(["Age, years, median (IQR)", *[f"{x.AGE.median():.1f} ({x.AGE.quantile(.25):.1f}–{x.AGE.quantile(.75):.1f})" for x in (C[g] for g in GROUPS)]])
for s, lab in [("I", "Stage I"), ("II", "Stage II"), ("III", "Stage III"), ("IV", "Stage IV"), ("Not available", "Not available")]:
    rows.append([lab, *[npct((C[g].stage_main == s).sum(), len(C[g])) for g in GROUPS]])
for h in ["Squamous cell carcinoma", "Adenocarcinoma", "Adenosquamous carcinoma"]:
    rows.append([h, *[npct((C[g].histo == h).sum(), len(C[g])) for g in GROUPS]])
rows.append(["PFS events", *[npct(C[g].pfs_event.sum(), len(C[g])) for g in GROUPS]])
rows.append(["Deaths", *[npct(C[g].os_event.sum(), len(C[g])) for g in GROUPS]])
out = pd.DataFrame(rows, columns=["characteristic", *GROUPS])
out.to_csv(ROOT / "results" / "analysis" / "table1_characteristics.csv", index=False)
print(out.to_string(index=False))
