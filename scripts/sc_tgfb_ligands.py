"""TGFB1/2/3 mRNA by annotated compartment in GSE208653 (3 cancers; annotation from gse208653_cell_obs.csv)."""
import os, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
os.chdir(ROOT / "results" / "analysis")  # these scripts read/write their tables with paths relative to results/analysis
import numpy as np, pandas as pd, anndata as an, scipy.sparse as sp
ad = an.read_h5ad(str(ROOT / "data" / "geo_screen" / "GSE208653" / "gse208653_aligned.h5ad"))
G = ["TGFB1", "TGFB2", "TGFB3"]; ORDER = ["Epithelial", "Fibroblast/CAF", "Endothelial", "Myeloid", "T/NK", "B/Plasma", "Mast"]
X = ad[:, G].X; X = X.toarray() if sp.issparse(X) else np.asarray(X)
C = ad[:, G].layers["counts"]; C = C.toarray() if sp.issparse(C) else np.asarray(C)
df = pd.DataFrame(X, columns=G, index=ad.obs_names); cnt = pd.DataFrame(C, columns=G, index=ad.obs_names)
df["cell_type"] = ad.obs.cell_type.astype(str).values; df["sample"] = ad.obs["sample"].astype(str).values
rows = []
for scope, sub in [("all3", df)] + [(s, df[df["sample"] == s]) for s in ["SCC_4", "SCC_5", "ADC_6"]] + [("SCC_pooled", df[df["sample"].str.startswith("SCC")])]:
    for ct in ORDER:
        s = sub[sub.cell_type == ct]
        for g in G:
            v = s[g]; c = cnt.loc[s.index, g]
            rows.append(dict(scope=scope, cell_type=ct, gene=g, n_cells=len(s), mean_lognorm=float(v.mean()) if len(s) else np.nan,
                             pct_expressing=float((c > 0).mean() * 100) if len(s) else np.nan,
                             mean_in_expressing=float(v[c > 0].mean()) if (c > 0).any() else np.nan,
                             total_counts=int(c.sum())))
t = pd.DataFrame(rows); t.to_csv("sc_tgfb_ligands_by_celltype.csv", index=False)
# share of all TGFB-ligand UMI (cell-type contribution) per gene in all 3 samples
a = t[t.scope == "all3"].copy(); a["share_of_umis_pct"] = a.groupby("gene").total_counts.transform(lambda x: x / x.sum() * 100)
a.to_csv("sc_tgfb_ligands_all3.csv", index=False)
pd.set_option("display.width", 200)
print(a.pivot(index="cell_type", columns="gene", values=["mean_lognorm", "pct_expressing", "share_of_umis_pct"]).loc[ORDER].round(3).to_string())
for sc_ in ["SCC_4", "SCC_5", "ADC_6"]:
    b = t[t.scope == sc_]; print(sc_); print(b.pivot(index="cell_type", columns="gene", values="mean_lognorm").loc[ORDER].round(3).to_string())
# Wilcoxon-type check: is each gene highest in a compartment vs rest?
from scipy.stats import mannwhitneyu
for g in G:
    m = a[a.gene == g].set_index("cell_type").mean_lognorm; top = m.idxmax()
    p = mannwhitneyu(df.loc[df.cell_type == top, g], df.loc[df.cell_type != top, g], alternative="greater").pvalue
    print(g, "highest mean in", top, round(m.max(), 3), "MWU vs others p=", p)
