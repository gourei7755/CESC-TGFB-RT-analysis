"""Check that every number printed in the manuscript text, Tables 1-3 and the Supplementary Data equals the value in its source CSV
(results/analysis, results/figures/source_data), formatted as printed in the manuscript.

Usage (from the repository root; the manuscript files are not part of the repository):
    python scripts/verify_numbers.py --manuscript JRR_Manuscript_unblinded.docx --tables-dir tables/ --supplement Supplementary_Data.docx

Each check is (id, location, where, template, [(csv, row_filter, column, fmt), ...]).
where = paragraph key (substring of exactly one manuscript paragraph), 'T1:<row label>', 'T2:<model label>', 'T3:<row index>',
or a Supplementary Table S1/S2 row label. The template uses {} placeholders filled with the formatted CSV values.
The two complete-case-count checks (R3-CC5/CC6) are recomputed from scripts/reanalysis_tier3.py and scripts/rigor_common.py and need
data/ and results/reanalysis/ (see DATA.md); they are skipped with a message when those inputs are absent.
Writes results/verification/number_check_results.csv and prints "<matched>/<total> matched".
"""
import argparse, sys, math, json
from pathlib import Path
import pandas as pd
from docx import Document
ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--manuscript", required=True); ap.add_argument("--tables-dir", required=True); ap.add_argument("--supplement", required=True)
ap.add_argument("--out", default=str(ROOT / "results" / "verification" / "number_check_results.csv"))
args = ap.parse_args()
MS = args.manuscript; SUP = args.supplement; TABDIR = args.tables_dir
A = str(ROOT / "results" / "analysis") + "/"; F = str(ROOT / "results" / "figures" / "source_data") + "/"
def f2(x): return f"{x:.2f}".replace("-", "−")
def f1(x): return f"{x:.1f}"
def fint(x): return f"{int(round(x)):,}"
def fp(p):  # p-value style: <0.001; 2 significant digits below 0.1; 2 decimals at >= 0.1
    if p < 0.001: return "< 0.001"
    if round(p, 2) >= 0.1: return f"{p:.2f}"
    d = -int(math.floor(math.log10(p))) + 1; return f"{p:.{d}f}"
def fpn(p): return fp(p).replace("< ", "<")  # table style
def f3(x): return f"{x:.3f}".replace("-", "−")
FMT = dict(f2=f2, f1=f1, f3=f3, int=fint, p=fp, pn=fpn)
_cache = {}
def val(csv, flt, col):
    if csv not in _cache: _cache[csv] = pd.read_csv(A + csv if not csv.startswith("fig") else F + csv)
    d = _cache[csv]
    for k, v in flt.items(): d = d[d[k] == v]
    assert len(d) == 1, (csv, flt, len(d)); return float(d.iloc[0][col])
os_ = "os_results.csv"; cc = "compartment_cox_rerun.csv"; ex = "extra_sensitivity.csv"; lig = "sc_tgfb_ligands_all3.csv"
def osr(a, *cols): return [(os_, {"analysis": a}, c, f) for c, f in cols]
def ccr(s, *cols): return [(cc, {"score": s}, c, f) for c, f in cols]
def exr(s, *cols): return [(ex, {"score": s}, c, f) for c, f in cols]
def lg(ct, g, col, f): return (lig, {"cell_type": ct, "gene": g}, col, f)
HR3 = (("hr", "f2"), ("lo", "f2"), ("hi", "f2"), ("p", "p"))
E = []
def add(i, loc, where, tpl, src): E.append((i, loc, where, tpl, src))
OSP = "The TGF-β score showed the same pattern for OS"
add("OS-1", "3.2", OSP, "HR {} per 1 SD, 95% CI {}–{}, p = {}", osr("OS RT+ uni z_TGFB", *HR3))
add("OS-2", "3.2", OSP, "model set (i) (HR {}, {}–{}, p {}; n = {}, {} deaths)", osr("OS RT+ model (i)", ("hr", "f2"), ("lo", "f2"), ("hi", "f2"), ("p", "p"), ("n", "int"), ("events", "int")))
add("OS-3", "3.2", OSP, "model set (ii) (HR {}, {}–{}, p = {}; n = {}, {} deaths)", osr("OS RT+ model (ii)", *HR3, ("n", "int"), ("events", "int")))
add("OS-4", "3.2", OSP, "model set (iii) (HR {}, {}–{}, p = {}; n = {}, {} deaths)", osr("OS RT+ model (iii)", *HR3, ("n", "int"), ("events", "int")))
add("OS-5", "3.2", OSP, "squamous subgroup (HR {}, {}–{}, p = {}; n = {}, {} deaths)", osr("OS RT+ squamous subgroup (SCC+ASC)", *HR3, ("n", "int"), ("events", "int")))
add("OS-6", "3.2", OSP, "log-rank p = {}; HR {}, {}–{}, p = {}", osr("OS RT+ median split log-rank", ("p", "p")) + osr("OS RT+ median split (high vs low)", *HR3))
add("OS-7", "3.2", OSP, "OS was {} (95% CI {}–{}) in the high-score group and {} ({}–{})", osr("OS RT+ KM high 60mo", ("hr", "f2"), ("lo", "f2"), ("hi", "f2")) + osr("OS RT+ KM low 60mo", ("hr", "f2"), ("lo", "f2"), ("hi", "f2")))
add("OS-8", "3.2", OSP, "({} patients remaining at risk in each)", osr("OS RT+ KM high 60mo", ("n", "int")))
add("OS-8b", "3.2", OSP, "({} patients remaining at risk in each)", osr("OS RT+ KM low 60mo", ("n", "int")))
add("OS-9", "3.2", OSP, "OS in RT+ patients (HR {}, {}–{}, p = {})", osr("OS RT+ uni z_EMT", *HR3))
add("OS-10", "3.2", OSP, "OS (HR {}, {}–{}, p = {}; n = {}, {} deaths)", osr("OS RT- uni z_TGFB", *HR3, ("n", "int"), ("events", "int")))
add("OS-11", "3.2", OSP, "not significant (HR {}, {}–{}, p = {}; n = {}, {} deaths", osr("OS interaction (i)", *HR3, ("n", "int"), ("events", "int")))
add("OS-12", "3.2", OSP, "with histology, HR {}, {}–{}, p = {}; n = {}, {} deaths", osr("OS interaction (iii)", *HR3, ("n", "int"), ("events", "int")))
add("OS-13", "3.2", OSP, "(Schoenfeld p = {})", osr("OS RT+ model (iii) Schoenfeld z_TGFB", ("p", "p")))
add("OS-14b", "3.2", OSP, "({} vs {} deaths", osr("OS RT+ median split log-rank", ("ev_high", "int"), ("ev_low", "int")))
add("OS-15", "Abstract", "Transforming growth factor-β (TGF-β) signaling shapes", "and overall survival ({}, {}–{}; adjusted, {}, {}–{})", osr("OS RT+ uni z_TGFB", ("hr", "f2"), ("lo", "f2"), ("hi", "f2")) + osr("OS RT+ model (iii)", ("hr", "f2"), ("lo", "f2"), ("hi", "f2")))
dr = "deaths_by_rt.csv"
add("OS-16", "2.1", "This retrospective study used publicly available", "there were {} deaths ({} RT+, {} RT− and {} with unknown", [(dr, {"group": "Total"}, "deaths", "int"), (dr, {"group": "RT+"}, "deaths", "int"), (dr, {"group": "RT-"}, "deaths", "int"), (dr, {"group": "RT status unknown"}, "deaths", "int")])
for g, lab in [("RT+", "RT+"), ("RT-", "RT−"), ("RT status unknown", "unknown"), ("Total", "Total")]:
    add(f"T1-{lab}", "Table 1 Deaths", "T1:Deaths", "{} ({})", [(dr, {"group": g}, "deaths", "int"), (dr, {"group": g}, "pct", "f1")])
T3 = [("OS RT+ uni z_TGFB", 1), ("OS RT+ model (i)", 2), ("OS RT+ model (ii)", 3), ("OS RT+ model (iii)", 4), ("OS RT+ median split (high vs low)", 5), ("OS RT+ squamous subgroup (SCC+ASC)", 6),
      ("OS RT- uni z_TGFB", 7), ("OS RT- model (iii)", 8), ("OS All uni z_TGFB", 9), ("OS interaction (i)", 10), ("OS interaction (iii)", 11)]
for a, r in T3:
    add(f"T3-{r}", f"Table 3 row {r}", f"T3:{r}", "{} | {} | {} ({}–{}) | {}", osr(a, ("n", "int"), ("events", "int"), ("hr", "f2"), ("lo", "f2"), ("hi", "f2"), ("p", "pn")))
cm = "caf_matrix_compare.csv"
add("CA-4", "Limitations", "This study has several limitations.", "(Spearman ρ = {} between them; adjusted for stage and age, HR per 1 SD {}, {}–{}, p = {}, with cBioPortal z-scores versus {}, {}–{}, p = {}, with UCSC Xena TPM; n = {}, {} events)",
    [(cm, {"score": "spearman cbio vs xena"}, "hr", "f2")] + [(cm, {"score": "CAF_cbio_z", "model": "model set (i): stage_adv + age"}, c, f) for c, f in HR3] + [(cm, {"score": "CAF_xena_z", "model": "model set (i): stage_adv + age"}, c, f) for c, f in HR3] +
    [(cm, {"score": "CAF_xena_z", "model": "model set (i): stage_adv + age"}, "n", "int"), (cm, {"score": "CAF_xena_z", "model": "model set (i): stage_adv + age"}, "events", "int")])
# ---- CAF adjustment sensitivity (Abstract, 3.5, Discussion, Table 2)
ta = "tgfb_adj_xena_caf.csv"
def tar(model, term, *cols): return [(ta, {"model": model, "term": term}, c, f) for c, f in cols]
K42R3 = "We asked whether the TGF-β score is simply a marker"
M0, MC, MX = "stage_adv + age", "stage_adv + age + CAF_core (cBioPortal)", "stage_adv + age + CAF_xena_z"
add("ADJ-1", "Abstract", "Transforming growth factor-β (TGF-β) signaling shapes", "remained significant ({} to {}; {}, {}–{}, with an alternative fibroblast score)", tar(M0, "z_TGFB", ("hr", "f2")) + tar(MC, "z_TGFB", ("hr", "f2")) + tar(MX, "z_TGFB", ("hr", "f2"), ("lo", "f2"), ("hi", "f2")))
add("ADJ-2", "3.5/Fig 5B", "We asked whether the TGF-β score is simply a marker", "it was {} ({}–{}) with stage and age only, {} ({}–{}, p = {}) after the 4-gene CAF score was added", tar(M0, "z_TGFB", ("hr", "f2"), ("lo", "f2"), ("hi", "f2")) + tar(MC, "z_TGFB", ("hr", "f2"), ("lo", "f2"), ("hi", "f2"), ("p", "p")))
add("ADJ-3", "3.5/Fig 5B", "We asked whether the TGF-β score is simply a marker", "remained significant ({}, 95% CI {}–{}, p = {}; same {} patients and {} events", tar(MX, "z_TGFB", ("hr", "f2"), ("lo", "f2"), ("hi", "f2"), ("p", "p"), ("n", "int"), ("events", "int")))
add("ADJ-4", "Discussion", "Second, single-cell data show the highest TGF-β scores", "({} to {} with the cBioPortal-based CAF score and to {} with the Xena-based score)", tar(M0, "z_TGFB", ("hr", "f2")) + tar(MC, "z_TGFB", ("hr", "f2")) + tar(MX, "z_TGFB", ("hr", "f2")))
add("ADJ-5", "Table 2", "T2:Model set (i) plus primary CAF score (UCSC Xena TPM)", "{} | {} | {} ({}–{}) | {}", tar(MX, "z_TGFB", ("n", "int"), ("events", "int"), ("hr", "f2"), ("lo", "f2"), ("hi", "f2"), ("p", "pn")))
add("ADJ-6", "Table 2", "T2:Model set (i) plus primary CAF score (cBioPortal z-scores)", "{} | {} | {} ({}–{}) | {}", tar(MC, "z_TGFB", ("n", "int"), ("events", "int"), ("hr", "f2"), ("lo", "f2"), ("hi", "f2"), ("p", "pn")))
# ---- TGFB ligands single cell (3.3)
PL = "Because the TGF-β and EMT scores measure the response to TGF-β"
add("SC-1", "3.3/Fig S1", PL, "mast cells ({}), T/NK cells ({}), endothelial cells ({}) and myeloid cells ({})", [lg("Mast", "TGFB1", "mean_lognorm", "f2"), lg("T/NK", "TGFB1", "mean_lognorm", "f2"), lg("Endothelial", "TGFB1", "mean_lognorm", "f2"), lg("Myeloid", "TGFB1", "mean_lognorm", "f2")])
add("SC-2", "3.3/Fig S1", PL, "they contributed {}% and {}% of all detected", [lg("T/NK", "TGFB1", "share_of_umis_pct", "f1"), lg("Myeloid", "TGFB1", "share_of_umis_pct", "f1")])
add("SC-3", "3.3/Fig S1", PL, "(mean {}; detected in {}% of fibroblasts/CAFs", [lg("Fibroblast/CAF", "TGFB3", "mean_lognorm", "f2"), lg("Fibroblast/CAF", "TGFB3", "pct_expressing", "f1")])
add("SC-4", "3.3/Fig S1", PL, "≤ {}% of cells in each other compartment", [("sc_tgfb3_max_other.csv", {"gene": "TGFB3"}, "max_pct_other", "f1")])
add("SC-5", "3.3/Fig S1", PL, "which contributed {}% of", [lg("Fibroblast/CAF", "TGFB3", "share_of_umis_pct", "f1")])
add("SC-6", "3.3/Fig S1", PL, "fibroblasts/CAFs ({}; {}% of cells)", [lg("Fibroblast/CAF", "TGFB2", "mean_lognorm", "f2"), lg("Fibroblast/CAF", "TGFB2", "pct_expressing", "f1")])
add("SC-7", "3.3/Fig S1", PL, "epithelial cells contributed {}% of", [lg("Epithelial", "TGFB2", "share_of_umis_pct", "f1")])
# ---- TGFB ligands bulk (3.3, Table S1)
add("BK-1", "3.3", PL, "(HR {}, 95% CI {}–{}, p = {})", ccr("TGFB1", ("mv_hr", "f2"), ("mv_lo", "f2"), ("mv_hi", "f2"), ("mv_p", "p")))
add("BK-2", "3.3", PL, "(HR {}, {}–{}, p = {}), but not", ccr("TGFB2", ("mv_hr", "f2"), ("mv_lo", "f2"), ("mv_hi", "f2"), ("mv_p", "p")))
add("BK-3", "3.3", PL, "(HR {}, {}–{}, p = {}), were associated", ccr("TGFB3", ("mv_hr", "f2"), ("mv_lo", "f2"), ("mv_hi", "f2"), ("mv_p", "p")))
add("BK-4", "3.3", PL, "HR {}, p = {}; TGFB2, HR {}, p = {}; TGFB3, HR {}, p = {})", ccr("TGFB1", ("uni_hr", "f2"), ("uni_p", "p")) + ccr("TGFB2", ("uni_hr", "f2"), ("uni_p", "p")) + ccr("TGFB3", ("uni_hr", "f2"), ("uni_p", "p")))
add("BK-5", "3.3", PL, "CAF abundance score (ρ = {})", [("tgfb_ligand_bulk_correlations.csv", {"gene": "TGFB3", "vs": "CAF_abundance_harm"}, "rho", "f2")])
# ================= compartment scores, histology, distant progression =================
R2c = "r2/r2_compartment_cox.csv"; R2k = "r2/r2_score_correlations.csv"; R2d = "r2/r2_distant.csv"; R2n = "r2/r2_distant_counts.csv"; R2h = "r2/r2_histology_scores.csv"; R2o = "r2/r2_histology_outcome.csv"
SOV = "r2/sc_signature_overlap_r2.csv"; SPS = "r2/sc_per_sample_compartment.csv"; SSH = "r2/sc_stromal_share_by_sample.csv"; SCM = "r2/sc_compartment_mean_scores.csv"; STS = "r2/sc_tertile_split_by_sample.csv"
def rc_(s, *cols): return [(R2c, {"score": s}, c, f) for c, f in cols]
def rk(a, b, *cols): return [(R2k, {"a": a, "b": b}, c, f) for c, f in cols]
def di(e, ep, m, *cols): return [(R2d, {"exposure": e, "endpoint": ep, "model": m}, c, f) for c, f in cols]
def dn(e, g, *cols): return [(R2n, {"exposure": e, "group": g}, c, f) for c, f in cols]
def hsr(scope, v, *cols): return [(R2h, {"scope": scope, "variable": v}, c, f) for c, f in cols]
def hor(a, *cols): return [(R2o, {"analysis": a}, c, f) for c, f in cols]
def ov_(c, *cols): return [(SOV, {"compartment": c}, col, f) for col, f in cols]
def ps(s, ct, *cols): return [(SPS, {"sample": s, "cell_type": ct}, c, f) for c, f in cols]
def tsp(st, comp, samp, col): return (STS, {"set": st, "compartment": comp, "sample": samp}, col, "int")
def sh(s, col, f): return (SSH, {"sample": s}, col, f)
def cm_(ct, scope, col, f): return (SCM, {"cell_type": ct, "scope": scope}, col, f)
HRP = (("hr", "f2"), ("lo", "f2"), ("hi", "f2"), ("p", "p"))
def mvp(pref): return ((pref + "hr", "f2"), (pref + "lo", "f2"), (pref + "hi", "f2"), (pref + "p", "p"))
AB = "Transforming growth factor-β (TGF-β) signaling shapes"
add("R2-AB1", "Abstract", AB, "({}, {}–{}; {}, {}–{})", rc_("Endo_response", ("mv_hr", "f2"), ("mv_lo", "f2"), ("mv_hi", "f2")) + rc_("CAF_response", ("mv_hr", "f2"), ("mv_lo", "f2"), ("mv_hi", "f2")))
add("R2-AB2", "Abstract", AB, "as was CAF abundance ({}, {}–{}) but not endothelial abundance ({}, {}–{})", rc_("CAF_abundance", ("mv_hr", "f2"), ("mv_lo", "f2"), ("mv_hi", "f2")) + rc_("Endo_abundance", ("mv_hr", "f2"), ("mv_lo", "f2"), ("mv_hi", "f2")))
add("R2-AB3", "3.7 (JRR: clause cut from abstract)", "In an exploratory cause-specific analysis of RT+ patients with typed progression", "with typed progression ({} distant events", [("r2/r2_distant.csv", {"exposure": "z_TGFB", "endpoint": "distant (cause-specific)", "model": "univariable"}, "events", "int")])
K211 = "Single-cell RNA-sequencing data were obtained from GEO accession GSE208653"
K26 = "Two types of compartment score were computed."
add("R2-26a", "2.6", K26, "(for example, the {} endothelial cells)", ov_("Endothelial", ("n_cells_all3", "int")))
add("R2-26b", "2.6", K26, "The compartments contained {} endothelial cells ({} from the adenocarcinoma), {} fibroblast/CAF cells ({} from the adenocarcinoma) and {} epithelial cells ({} from the adenocarcinoma)",
    ov_("Endothelial", ("n_cells_all3", "int")) + [(SPS, {"sample": "ADC_6", "cell_type": "Endothelial"}, "n_cells", "int")] + ov_("CAF", ("n_cells_all3", "int")) + [(SPS, {"sample": "ADC_6", "cell_type": "Fibroblast/CAF"}, "n_cells", "int")] + ov_("Epithelial", ("n_cells_all3", "int")) + [(SPS, {"sample": "ADC_6", "cell_type": "Epithelial"}, "n_cells", "int")])
add("R2-26c", "2.6", K26, "(endothelial, {} high-score and {} low-score cells; fibroblast/CAF, {} and {}; epithelial, {} and {})", ov_("Endothelial", ("n_high_all3", "int"), ("n_low_all3", "int")) + ov_("CAF", ("n_high_all3", "int"), ("n_low_all3", "int")) + ov_("Epithelial", ("n_high_all3", "int"), ("n_low_all3", "int")))
add("R2-26d", "2.6", K26, "endothelial, {} cells; fibroblast/CAF, {} cells; epithelial, {} cells)", ov_("Endothelial", ("n_cells_scc_only", "int")) + ov_("CAF", ("n_cells_scc_only", "int")) + ov_("Epithelial", ("n_cells_scc_only", "int")))
add("R2-26f", "2.6", K26, "adenocarcinoma ({} patients) and adenosquamous carcinoma ({} patients) account for {} of the 168 RT+ tumors ({}%)",
    [(R2h, {"scope": "RT+", "variable": "z_TGFB"}, "n_adc", "int"), (R2h, {"scope": "RT+", "variable": "z_TGFB"}, "n_asc", "int"), (R2h, {"scope": "RT+", "variable": "z_TGFB"}, "n_nonscc", "int"), ("r2/derived_hist.csv", {"k": 1}, "pct_nonscc", "f1")])
P36 = "We next asked whether it is how strongly endothelial cells and fibroblasts respond"; P36b = "Sensitivity analyses of the response scores are shown in Supplementary Figure S3."
add("R2-36a", "3.6/Fig 6B", P36, "(endothelial response ρ = {}, p {}, versus endothelial abundance ρ = {}, p = {}; CAF response ρ = {}, p {}, versus CAF abundance ρ = {}, p {})",
    rc_("Endo_response", ("rho_TGFb_score", "f2"), ("rho_p", "p")) + rc_("Endo_abundance", ("rho_TGFb_score", "f2"), ("rho_p", "p")) + rc_("CAF_response", ("rho_TGFb_score", "f2"), ("rho_p", "p")) + rc_("CAF_abundance", ("rho_TGFb_score", "f2"), ("rho_p", "p")))
add("R2-36a2", "3.6", P36, "the epithelial response score correlated more weakly (ρ = {}, p = {}; Supplementary Table S1)", rc_("Epi_response", ("rho_TGFb_score", "f2"), ("rho_p", "p")))
add("R2-36b", "3.6/Fig 6B", P36, "(endothelial ρ = {}; CAF ρ = {})", rk("Endo_response", "Endo_abundance", ("rho", "f2")) + rk("CAF_response", "CAF_abundance", ("rho", "f2")))
add("R2-36c", "3.6/Fig 6C", P36, "a higher endothelial response score (HR {}, 95% CI {}–{}, p = {}), a higher CAF response score (HR {}, {}–{}, p = {})", rc_("Endo_response", *mvp("mv_")) + rc_("CAF_response", *mvp("mv_")))
add("R2-36d", "3.6/Fig 6C", P36, "a higher CAF abundance score (HR {}, {}–{}, p = {}) were each associated with shorter PFS, whereas the endothelial abundance score was not (HR {}, {}–{}, p = {})", rc_("CAF_abundance", *mvp("mv_")) + rc_("Endo_abundance", *mvp("mv_")))
add("R2-36e", "3.6/Fig 6C", P36, "(endothelial response, HR {}, {}–{}, p = {}; CAF response, {}, {}–{}, p = {}; endothelial abundance, {}, {}–{}, p = {}; CAF abundance, {}, {}–{}, p = {}; Supplementary Table S1)",
    rc_("Endo_response", *mvp("uni_")) + rc_("CAF_response", *mvp("uni_")) + rc_("Endo_abundance", *mvp("uni_")) + rc_("CAF_abundance", *mvp("uni_")))
add("R2-36f", "3.6/Fig S3A", P36b, "n = {}, {} events), the adjusted HRs were {} ({}–{}, p = {}) for the endothelial and {} ({}–{}, p = {}) for the CAF response score", rc_("Endo_response", ("scc_n", "int"), ("scc_ev", "int")) + rc_("Endo_response", *mvp("scc_")) + rc_("CAF_response", *mvp("scc_")))
add("R2-36g", "3.6/Fig S3A", P36b, "({} endothelial and {} CAF genes remained)", rc_("Endo_response_noTGF", ("n_genes", "int")) + rc_("CAF_response_noTGF", ("n_genes", "int")))
add("R2-36h", "3.6/Fig S3A", P36b, "endothelial response score remained associated with PFS (HR {}, {}–{}, p = {}), whereas the CAF response score was no longer significant (HR {}, {}–{}, p = {})", rc_("Endo_response_noTGF", *mvp("mv_")) + rc_("CAF_response_noTGF", *mvp("mv_")))
add("R2-36i", "3.6/Fig S3B", P36b, "(ρ = {}, p = {}) and strongly with the endothelial (ρ = {}) and CAF (ρ = {}) response scores", rk("pan_FTBRS", "z_TGFB", ("rho", "f2"), ("p", "p")) + rk("pan_FTBRS", "Endo_response", ("rho", "f2")) + rk("pan_FTBRS", "CAF_response", ("rho", "f2")))
add("R2-36j", "3.6/Fig S3A", P36b, "(adjusted HR {}, {}–{}, p = {}; Supplementary Figure S3A)", rc_("pan_FTBRS", *mvp("mv_")))
add("R2-36k", "3.6", P36b, "shared {} of 50 (endothelial) and {} of 50 (CAF) genes", ov_("Endothelial", ("n_shared_with_scc_only", "int")) + ov_("CAF", ("n_shared_with_scc_only", "int")))
add("R2-36l", "3.6/Fig S3A", P36b, "endothelial response score (HR {}, {}–{}, p = {}) but was not significant for the CAF response score (HR {}, {}–{}, p = {})", rc_("Endo_response_SCConly", *mvp("mv_")) + rc_("CAF_response_SCConly", *mvp("mv_")))
P37 = "In an exploratory cause-specific analysis of RT+ patients with typed progression"
add("R2-37a", "3.7/Fig 7A", P37, "{} distant events", di("z_TGFB", "distant (cause-specific)", "univariable", ("events", "int")))
add("R2-37b", "3.7/Fig 7A", P37, "was associated with distant progression (HR {}, 95% CI {}–{}, p = {}; adjusted for stage, age and histology, {}, {}–{}, p {}; n = {})",
    di("z_TGFB", "distant (cause-specific)", "univariable", *HRP) [:3] + di("z_TGFB", "distant (cause-specific)", "univariable", ("p", "p")) + di("z_TGFB", "distant (cause-specific)", "adjusted", ("hr", "f2"), ("lo", "f2"), ("hi", "f2"), ("p", "p"), ("n", "int")))
add("R2-37c", "3.7/Fig 7A", P37, "neither the endothelial response score (HR {}, {}–{}, p = {}) nor the CAF response score (HR {}, {}–{}, p = {}) was significantly", di("Endo_response", "distant (cause-specific)", "univariable", *HRP) + di("CAF_response", "distant (cause-specific)", "univariable", *HRP))
add("R2-37d", "3.7/Fig 7A", P37, "(endothelial, {}, {}–{}, p = {}; CAF, {}, {}–{}, p = {}; Figure 7A)", di("Endo_response", "distant (cause-specific)", "adjusted", *HRP) + di("CAF_response", "distant (cause-specific)", "adjusted", *HRP))
add("R2-37e", "3.7/Fig 7B-C", P37, "occurred in {} of {} tumors in the high-score group and {} of {} in the low-score group (Figure 7B), and in {} of {} tumors with an endothelial response score above the median and {} of {} with a score below it",
    dn("z_TGFB", "High", ("distant", "int"), ("n", "int")) + dn("z_TGFB", "Low", ("distant", "int"), ("n", "int")) + dn("Endo_response", "High", ("distant", "int"), ("n", "int")) + dn("Endo_response", "Low", ("distant", "int"), ("n", "int")))
H38 = "Among the 168 RT+ patients, 140 had squamous cell carcinoma"
add("R2-38a", "3.8", H38, "{} had squamous cell carcinoma, {} adenocarcinoma and {} adenosquamous carcinoma", hsr("RT+", "z_TGFB", ("n_scc", "int"), ("n_adc", "int"), ("n_asc", "int")))
add("R2-38b", "3.8/Table S2", H38, "(median {} versus {}, Mann–Whitney p = {})", hsr("RT+", "z_TGFB", ("median_adc", "f2"), ("median_scc", "f2"), ("p_mwu_adc_vs_scc", "p")))
add("R2-38c", "3.8/Table S2", H38, "(adenocarcinoma plus adenosquamous carcinoma) and squamous cell carcinoma (median {} versus {}, p = {})", hsr("RT+", "z_TGFB", ("median_nonscc", "f2"), ("median_scc", "f2"), ("p_mwu_nonscc_vs_scc", "p")))
add("R2-38d", "3.8/Table S2", H38, "the endothelial response (p = {}), CAF response (p = {}), endothelial abundance (p = {}) and CAF abundance (p = {}) scores", hsr("RT+", "Endo_response", ("p_mwu_adc_vs_scc", "p")) + hsr("RT+", "CAF_response", ("p_mwu_adc_vs_scc", "p")) + hsr("RT+", "Endo_abundance", ("p_mwu_adc_vs_scc", "p")) + hsr("RT+", "CAF_abundance", ("p_mwu_adc_vs_scc", "p")))
add("R2-38e", "3.8", H38, "(HR {}, {}–{}, p = {}; adjusted for stage and age, HR {}, {}–{}, p = {}; n = {}, {} events)", hor("non-SCC vs SCC, univariable", *HRP) + hor("non-SCC vs SCC, stage+age", *HRP, ("n", "int"), ("events", "int")))
add("R2-38f", "3.8", H38, "In the 28 non-squamous patients ({} PFS events), the TGF-β score was associated with PFS (HR {}, {}–{}, p = {})", hor("TGF-b score, non-SCC subgroup, univariable", ("events", "int")) + hor("TGF-b score, non-SCC subgroup, univariable", *HRP))
add("R2-38g", "3.8", H38, "interaction was not significant (HR {}, {}–{}, p = {})", hor("TGF-b score x non-SCC interaction (PFS, RT+)", *HRP))
add("R2-38h", "3.8", H38, "In the {} non-squamous patients", hor("TGF-b score, non-SCC subgroup, univariable", ("n", "int")))
P3S = "To locate the cells that respond to TGF-β"
add("R2-33a", "3.3", P3S, "Mean per-cell TGF-β score was highest in endothelial cells ({}), followed by fibroblasts/CAFs ({}), while the epithelial, myeloid, T/NK, B/plasma and mast compartments ranged from {} to {} (Figure 3A)", [cm_("Endothelial", "all3", "mean_TGFB", "f2"), cm_("Fibroblast/CAF", "all3", "mean_TGFB", "f2"), cm_("B/Plasma", "all3", "mean_TGFB", "f2"), cm_("Epithelial", "all3", "mean_TGFB", "f2")])
add("R2-33b", "3.3", P3S, "The EMT score was concentrated in fibroblasts/CAFs ({}), followed by endothelial cells ({})", [cm_("Fibroblast/CAF", "all3", "mean_EMT", "f2"), cm_("Endothelial", "all3", "mean_EMT", "f2")])
add("R2-33c", "3.3/Fig 3C", P3S, "in the adenocarcinoma ADC_6 ({}; {} endothelial cells) and in the squamous cell carcinomas SCC_4 ({}; {} cells) and SCC_5 ({}; {} cells), followed by fibroblasts/CAFs ({}, {} and {}, respectively)",
    ps("ADC_6", "Endothelial", ("mean_TGFB", "f2"), ("n_cells", "int")) + ps("SCC_4", "Endothelial", ("mean_TGFB", "f2"), ("n_cells", "int")) + ps("SCC_5", "Endothelial", ("mean_TGFB", "f2"), ("n_cells", "int")) + ps("ADC_6", "Fibroblast/CAF", ("mean_TGFB", "f2")) + ps("SCC_4", "Fibroblast/CAF", ("mean_TGFB", "f2")) + ps("SCC_5", "Fibroblast/CAF", ("mean_TGFB", "f2")))
add("R2-33d", "3.3/Fig 3C", P3S, "the EMT score was highest in fibroblasts/CAFs in all three tumors ({}, {} and {})", ps("ADC_6", "Fibroblast/CAF", ("mean_EMT", "f2")) + ps("SCC_4", "Fibroblast/CAF", ("mean_EMT", "f2")) + ps("SCC_5", "Fibroblast/CAF", ("mean_EMT", "f2")))
add("R2-33e", "3.3/Fig 3D", P3S, "{}% of the cells of ADC_6 ({} of {}), compared with {}% of SCC_4 ({} of {}) and {}% of SCC_5 ({} of {})",
    [sh("ADC_6", "pct", "f1"), sh("ADC_6", "n_stromal", "int"), (SPS_N := "r2/sc_sample_totals.csv", {"sample": "ADC_6"}, "n_cells", "int"), sh("SCC_4", "pct", "f1"), sh("SCC_4", "n_stromal", "int"), (SPS_N, {"sample": "SCC_4"}, "n_cells", "int"), sh("SCC_5", "pct", "f1"), sh("SCC_5", "n_stromal", "int"), (SPS_N, {"sample": "SCC_5"}, "n_cells", "int")])
add("R2-21a", "2.1", K211, "{} cells retained: {} from SCC_4, {} from SCC_5 and {} from ADC_6", [(SPS_N, {"sample": "ALL"}, "n_cells", "int"), (SPS_N, {"sample": "SCC_4"}, "n_cells", "int"), (SPS_N, {"sample": "SCC_5"}, "n_cells", "int"), (SPS_N, {"sample": "ADC_6"}, "n_cells", "int")])
DIS = "In the compartment analysis, the response scores of both endothelial cells"
add("R2-D1", "Discussion", DIS, "(ρ = {}) and their hazard ratios were close ({} and {})", rk("Endo_response", "Endo_abundance", ("rho", "f2")) + rc_("Endo_response", ("mv_hr", "f2")) + rc_("Endo_abundance", ("mv_hr", "f2")))
add("R2-D2", "Discussion", DIS, "(ρ = {} and {} versus {} and {})", rc_("Endo_response", ("rho_TGFb_score", "f2")) + rc_("CAF_response", ("rho_TGFb_score", "f2")) + rc_("Endo_abundance", ("rho_TGFb_score", "f2")) + rc_("CAF_abundance", ("rho_TGFb_score", "f2")))
DADC = "Because adenocarcinoma and adenosquamous carcinoma account for"
add("R2-D3", "Discussion", DADC, "{} of the 168 RT+ patients ({} and {})", [(R2h, {"scope": "RT+", "variable": "z_TGFB"}, "n_nonscc", "int"), (R2h, {"scope": "RT+", "variable": "z_TGFB"}, "n_adc", "int"), (R2h, {"scope": "RT+", "variable": "z_TGFB"}, "n_asc", "int")])
add("R2-D4", "Discussion", DADC, "({}% versus {}% in each squamous cell carcinoma) and its endothelial cells had the highest TGF-β score ({} versus {} and {})", [sh("ADC_6", "pct", "f1"), sh("SCC_4", "pct", "f1")] + ps("ADC_6", "Endothelial", ("mean_TGFB", "f2")) + ps("SCC_4", "Endothelial", ("mean_TGFB", "f2")) + ps("SCC_5", "Endothelial", ("mean_TGFB", "f2")))
add("R2-D5", "Discussion", DADC, "(median {} versus {}, p = {})", hsr("RT+", "z_TGFB", ("median_adc", "f2"), ("median_scc", "f2"), ("p_mwu_adc_vs_scc", "p")))
add("R2-D6", "Discussion", DADC, "(HR {}, 95% CI {}–{}, p = {}). The TGF-β score was associated with PFS in the 28 non-squamous patients (HR {}, {}–{}, p = {}; {} events), with no evidence that the association differed from that in squamous tumors (interaction p = {})",
    hor("non-SCC vs SCC, univariable", *HRP) + hor("TGF-b score, non-SCC subgroup, univariable", *HRP, ("events", "int")) + hor("TGF-b score x non-SCC interaction (PFS, RT+)", ("p", "p")))
DL = "in these data, in which only 16 distant events could be typed"
add("R2-D8", "Discussion", "The endothelial response signature combined endothelial identity genes", "only {} distant events", di("z_TGFB", "distant (cause-specific)", "univariable", ("events", "int")))
LIM = "This study has several limitations."
add("R2-L1", "Limitations", LIM, "with {} endothelial cells, of which {} came from the adenocarcinoma and only {} from SCC_5", ov_("Endothelial", ("n_cells_all3", "int")) + ps("ADC_6", "Endothelial", ("n_cells", "int")) + ps("SCC_5", "Endothelial", ("n_cells", "int")))
add("R2-26g", "2.6", K26, "squamous cell carcinoma samples only ({} cells; endothelial", [("r2/sc_sample_totals.csv", {"sample": "SCC_ONLY"}, "n_cells", "int")])
# ------------------------------------------------------------------ run
import re
_sp = pd.read_csv(A + SPS); _tot = _sp.groupby("sample").n_cells.sum().reset_index(); _tot = pd.concat([_tot, pd.DataFrame([{"sample": "ALL", "n_cells": _sp.n_cells.sum()}, {"sample": "SCC_ONLY", "n_cells": _sp[_sp["sample"] != "ADC_6"].n_cells.sum()}])])
_cache["r2/sc_sample_totals.csv"] = _tot.reset_index(drop=True)  # derived: sum of per-sample compartment counts
_h = pd.read_csv(A + R2h); _r = _h[(_h.scope == "RT+") & (_h.variable == "z_TGFB")].iloc[0]
_cache["r2/derived_hist.csv"] = pd.DataFrame([dict(k=1, n_rt=_r.n_scc + _r.n_adc + _r.n_asc, pct_nonscc=100.0 * _r.n_nonscc / (_r.n_scc + _r.n_adc + _r.n_asc))])
def ptexts(path):
    d = Document(path); return [p.text for p in d.paragraphs], d.tables
mp, _mt0 = ptexts(MS); sp, stb = ptexts(SUP)
mp = [re.sub(r"\[(\d{1,2}(?:, \d{1,2})*)\]", r"(\1)", p) for p in mp]   # JRR [n] citations -> (n) for matching only
mt = [Document(str(Path(TABDIR) / f"Table{k}.docx")).tables[0] for k in (1, 2, 3)]
assert not _mt0, "JRR manuscript must not contain tables"

# ---- section 3.5 (checked against the figure source data)
f5a = "fig5A_stromal_correlations.csv"; f5b = "fig5B_stromal_score_cox.csv"; f5d = "fig5D_caf_mediation.csv"; f5c = "fig5C_tgfb_hr_caf_adjustment.csv"
def c5(sc, tg, *cols): return [(f5a, {"score": sc, "target": tg}, c, f) for c, f in cols]
add("R3-35a", "3.5/Fig 5A", K42R3, "(4-gene CAF score, ρ = {}, p = {}; 12-gene CAF score, ρ = {}, p = {})", c5("CAF score (primary)", "z_TGFB", ("rho", "f2"), ("p", "p")) + c5("CAF score (broad)", "z_TGFB", ("rho", "f2"), ("p", "p")))
add("R3-35b", "3.5/Fig 5A", K42R3, "endothelial marker score (ρ = {}, p = {})", c5("Endothelial score", "z_TGFB", ("rho", "f2"), ("p", "p")))
add("R3-35c", "3.5/Fig 5A", K42R3, "(ρ = {} with both CAF scores)", c5("CAF score (primary)", "z_EMT", ("rho", "f2")))
add("R3-35c2", "3.5/Fig 5A", K42R3, "(ρ = {} with both CAF scores)", c5("CAF score (broad)", "z_EMT", ("rho", "f2")))
add("R3-35d", "3.5/Fig S2A", K42R3, "the correlation was ρ = {} (Supplementary Figure S2A)", [(f5a, {"target": "EMT excluding shared CAF/ECM genes"}, "rho", "f2")])
add("R3-35e", "3.5/Fig S2B", K42R3, "(4-gene CAF score, HR {}, {}–{}, p = {}; 12-gene CAF score, {}, {}–{}, p = {}; endothelial score, {}, {}–{}, p = {}; n = {})",
    [(f5b, {"score": "CAF score (primary)"}, c, f) for c, f in (("hr", "f2"), ("hr_low", "f2"), ("hr_high", "f2"), ("p", "p"))] + [(f5b, {"score": "CAF score (broad)"}, c, f) for c, f in (("hr", "f2"), ("hr_low", "f2"), ("hr_high", "f2"), ("p", "p"))] + [(f5b, {"score": "Endothelial score"}, c, f) for c, f in (("hr", "f2"), ("hr_low", "f2"), ("hr_high", "f2"), ("p", "p"), ("n", "int"))])
add("R3-35f", "3.5/Fig 5B", K42R3, "{} after the 12-gene CAF score was added (model set (i), adjusted for stage and age; n = {}, {} events)", [(f5c, {"model": "+ CAF score (broad)"}, c, f) for c, f in (("hr", "f2"), ("n", "int"), ("events", "int"))])
add("R3-35g", "3.5/Fig S2C", K42R3, "({} on the log-hazard scale, 95% CI {}–{}, of a total of {})", [(f5d, {"caf": "CAF score (primary)", "component": "Indirect (ACME)"}, c, "f3") for c in ("est", "lo", "hi")] + [(f5d, {"caf": "CAF score (primary)", "component": "Total"}, "est", "f3")])
add("R3-35h", "3.5/Fig S2C", K42R3, "({}, {} to {}) (Supplementary Figure S2C)", [(f5d, {"caf": "CAF score (primary)", "component": "Direct (ADE)"}, c, "f3") for c in ("est", "lo", "hi")])
add("R3-35i", "3.5", K42R3, "(product-of-coefficients approximation; n = {})", [(f5d, {"caf": "CAF score (primary)", "component": "Total"}, "n", "int")])
# ---- Figure 5 and 6 legends
add("R3-L5a", "Figure 5 legend", "Figure 5. Is the TGF-β score only a marker", "it stayed between {} and {}", tar(MX, "z_TGFB", ("hr", "f2")) + tar(M0, "z_TGFB", ("hr", "f2")))
add("R3-L5b", "Figure 5 legend", "Figure 5. Is the TGF-β score only a marker", "(model set (i); n = {}, {} events) and after a fibroblast marker score", tar(M0, "z_TGFB", ("n", "int"), ("events", "int")))
add("R3-L6a", "Figure 6 legend", "Figure 6. Two scores for each stromal cell type", "(for example, the {} endothelial cells of the three tumors)", ov_("Endothelial", ("n_cells_all3", "int")))
add("R3-L6b", "Figure 6 legend", "Figure 6. Two scores for each stromal cell type", "adjusted for stage, age and histology (model set (iii); n = {}, {} events)", rc_("Endo_response", ("mv_n", "int"), ("mv_ev", "int")))
# ---- complete-case accounting for model sets (i) and (iii) (Figure 5B / 6C notes and legends), recomputed with the repository loaders
_extra = []
try:
    sys.path.insert(0, str(ROOT / "scripts"))
    import reanalysis_tier3 as _t3, rigor_common as _rc
    _a = _t3.load_analytic(); _a = _a[(_a.PFS_time > 0) & (_a.rt == "Yes")]
    _ci = _a[["stage_adv", "age", "z_TGFB", "CAF_core"]].notna().all(axis=1)
    _m = _rc.load_master(); _m = _m[_m.treatment_rt == 1]; _ciii = _m[["stage_advanced_bin", "AGE_perSD", "histology_scc"]].notna().all(axis=1)
    CC = dict(n_rt=len(_a), n_i=int(_ci.sum()), ev_i=int(_a.loc[_ci, "PFS_event"].sum()), miss_i=int((~_ci).sum()), miss_i_stage=int(_a.loc[~_ci, "stage_adv"].isna().sum()),
              n_iii=int(_ciii.sum()), ev_iii=int(_m.loc[_ciii, "pfs_event"].sum()), miss_iii=int((~_ciii).sum()), miss_iii_stage=int(_m.loc[~_ciii, "stage_advanced_bin"].isna().sum()), ev_miss_iii=int(_m.loc[~_ciii, "pfs_event"].sum()))
    assert CC["miss_i"] == CC["miss_i_stage"] and CC["miss_iii"] == CC["miss_iii_stage"]   # the only missing covariate is stage
    _l5 = "Model set (i) includes {n_i} of the {n_rt} RT+ patients because {miss_i} patients had neither a TCGA 2017 clinical stage nor a usable pathologic T/N stage".format(**CC)
    _l6 = "which was missing for {miss_iii} of the {n_rt} RT+ patients (none with a PFS event)".format(**CC) if CC["ev_miss_iii"] == 0 else "MISMATCH"
    _extra = [("R3-CC5", "Figure 5 legend", "Figure 5. Is the TGF-β score only a marker", _l5), ("R3-CC6", "Figure 6 legend", "Figure 6. Two scores for each stromal cell type", _l6)]
except Exception as e:  # data/ inputs not present
    print("complete-case checks R3-CC5/CC6 skipped:", repr(e)[:200])
def target(where):
    if where.startswith("T1:"):
        t = mt[0]; rows = [[c.text for c in r.cells] for r in t.rows]; r = [x for x in rows if x[0] == where[3:]]; assert len(r) == 1; return " | ".join(r[0][1:])
    if where.startswith("T2:"):
        t = mt[1]; rows = [[c.text for c in r.cells] for r in t.rows]; r = [x for x in rows if x[1] == where[3:]]; assert len(r) == 1, where; return " | ".join(r[0][2:])
    if where.startswith("T3:"):
        t = mt[2]; rows = [[c.text for c in r.cells] for r in t.rows]; return " | ".join(rows[int(where[3:])][2:])
    hits = [p for p in mp if where in p]
    if len(hits) != 1: return f"<<KEY NOT FOUND/UNIQUE: {len(hits)}>>"
    return hits[0]
res = []; verified_text = []
for i_, loc_, where_, s_ in _extra:
    ok_ = s_ in [p for p in mp if where_ in p][0]
    if ok_: verified_text.append(s_)
    res.append(dict(id=i_, location=loc_, where=where_[:60], expected_text=s_, match=ok_, source="recomputed: reanalysis_tier3.load_analytic / rigor_common.load_master complete cases"))
for i, loc, where, tpl, src in E:
    vals = [FMT[f](val(c, flt, col)) for c, flt, col, f in src]
    if where[:3] in ("T2:", "T3:"): vals = [v.replace("< ", "<") for v in vals]
    s = tpl.format(*vals); txt = target(where); ok = s in txt
    if ok: verified_text.append(s)
    res.append(dict(id=i, location=loc, where=where[:60], expected_text=s, match=ok, source=";".join(f"{c}[{json.dumps(flt, ensure_ascii=False)}].{col}" for c, flt, col, f in src)))
# ---- Supplementary Table S1 / S2 (independent re-format of CSV values, compared with the printed cells)
def mn(x): return f2(x)
def hrs(r, pre): return f"{mn(r[pre+'hr'])} ({mn(r[pre+'lo'])}–{mn(r[pre+'hi'])}), p = {fpn(r[pre+'p'])}"
S1rows = [("Endothelial abundance, harmonized 6 genes", R2c, "Endo_abundance", "r2"), ("CAF abundance, harmonized 4 genes", R2c, "CAF_abundance", "r2"), ("Endothelial abundance, original 8 genes", cc, "Endo_abundance", "old"), ("CAF abundance, original 8 genes", cc, "CAF_abundance", "old"),
          ("Endothelial response score (50 genes)", R2c, "Endo_response", "r2"), ("Endothelial response score, leave-TGF (44 genes)", R2c, "Endo_response_noTGF", "r2"), ("CAF response score (50 genes)", R2c, "CAF_response", "r2"), ("CAF response score, leave-TGF (34 genes)", R2c, "CAF_response_noTGF", "r2"),
          ("Epithelial response score (50 genes)", R2c, "Epi_response", "r2"), ("Epithelial response score, leave-TGF (47 genes)", R2c, "Epi_response_noTGF", "r2"),
          ("Epithelial abundance (7 genes)", R2c, "Epi_abundance", "r2"), ("pan-F-TBRS (28 genes)", R2c, "pan_FTBRS", "r2"), ("TGFB1 mRNA (bulk)", R2c, "TGFB1", "r2"), ("TGFB2 mRNA (bulk)", R2c, "TGFB2", "r2"), ("TGFB3 mRNA (bulk)", R2c, "TGFB3", "r2")]
SC_ONLY = [("Endothelial response score (50 genes)", "Endo_response_SCConly"), ("Endothelial response score, leave-TGF (46 genes)", "Endo_response_noTGF_SCConly"), ("CAF response score (50 genes)", "CAF_response_SCConly"), ("CAF response score, leave-TGF (45 genes)", "CAF_response_noTGF_SCConly"), ("Epithelial response score (50 genes)", "Epi_response_SCConly"), ("Epithelial response score, leave-TGF (44 genes)", "Epi_response_noTGF_SCConly")]
t = stb[0]; rows = [[c.text for c in r.cells] for r in t.rows]
def s1_check(i, label, csv, key, kind, occurrence=0):
    d = pd.read_csv(A + csv).set_index("score"); r = d.loc[key]
    rho = r["rho_zTGFB"] if kind == "old" else r["rho_TGFb_score"]
    exp = [f"{rho:.2f} ({fpn(r.rho_p)})", hrs(r, "uni_"), hrs(r, "mv_"), hrs(r, "scc_")]
    cand = [x for x in rows if len(set(x)) > 1 and x[0].startswith(label)]
    got = cand[occurrence][1:] if len(cand) > occurrence else None
    res.append(dict(id=i, location="Supplementary Table S1", where=label, expected_text=" | ".join(exp), match=(got == exp), source=f"{csv}[score={key}]"))
for lab, csv, key, kind in S1rows: s1_check("S1-" + key + ("-old" if kind == "old" else ""), lab, csv, key, kind)
for lab, key in SC_ONLY: s1_check("S1-" + key, lab, R2c, key, "r2", occurrence=(0 if "leave-TGF" in lab else 1))  # second occurrence of the same label = section C
# S2 scores
t2 = stb[1]; rows2 = [[c.text for c in r.cells] for r in t2.rows]
VNm = {"z_TGFB": "TGF-β score", "Endo_response": "Endothelial response score", "CAF_response": "CAF response score", "Endo_abundance": "Endothelial abundance score", "CAF_abundance": "CAF abundance score", "pan_FTBRS": "pan-F-TBRS"}
H = pd.read_csv(A + R2h)
for scope, off in [("RT+", 0), ("All 281", 1)]:
    for v, lab in VNm.items():
        r = H[(H.scope == scope) & (H.variable == v)].iloc[0]
        exp = [lab, mn(r.median_scc), mn(r.median_adc), mn(r.median_asc), fpn(r.p_mwu_adc_vs_scc), fpn(r.p_mwu_nonscc_vs_scc)]
        cand = [x for x in rows2 if x[0] == lab]
        res.append(dict(id=f"S2-{scope}-{v}", location="Supplementary Table S2", where=lab, expected_text=" | ".join(exp), match=(len(cand) > off and cand[off] == exp), source=f"{R2h}[scope={scope};variable={v}]"))
t3_ = stb[2]; rows3 = [[c.text for c in r.cells] for r in t3_.rows]
O = pd.read_csv(A + R2o)
LABS = {'non-SCC vs SCC, univariable': 'Non-squamous versus squamous histology, univariable', 'non-SCC vs SCC, stage+age': 'Non-squamous versus squamous histology, adjusted for stage and age', 'adenocarcinoma vs others, univariable': 'Adenocarcinoma versus all other histologies, univariable',
        'TGF-b score, non-SCC subgroup, univariable': 'TGF-β score (per 1 SD) in non-squamous patients, univariable', 'TGF-b score, SCC subgroup (SCC only, no ASC), univariable': 'TGF-β score (per 1 SD) in squamous cell carcinoma only, univariable',
        'TGF-b score, adenocarcinoma only, univariable': 'TGF-β score (per 1 SD) in adenocarcinoma only, univariable', 'TGF-b score x non-SCC interaction (PFS, RT+)': 'TGF-β score × non-squamous histology interaction (all RT+ patients)'}
for a_, lab in LABS.items():
    r = O[O.analysis == a_].iloc[0]; exp = [lab, f"{mn(r.hr)} ({mn(r.lo)}–{mn(r.hi)})", fpn(r.p), f"{int(r.n)} ({int(r.events)})"]
    cand = [x for x in rows3 if x[0] == lab]
    res.append(dict(id="S2b-" + a_[:30], location="Supplementary Table S2 (Cox)", where=lab, expected_text=" | ".join(exp), match=(len(cand) == 1 and cand[0] == exp), source=f"{R2o}[analysis={a_}]"))
# ---- gene names quoted in Section 3.7
G = pd.read_csv(A + "r2/response_signature_genes.csv"); G = G[G.set == "All3_primary"]
def gl(c): return set(G[G.compartment == c].gene)
def hm(c): return set(G[(G.compartment == c) & G.in_hallmark_TGFb].gene)
for gid, c, genes in [("GENE-endo-identity", "Endothelial", "PECAM1 ESAM CD93 MMRN2 PODXL S1PR1 ACVRL1".split()), ("GENE-endo-tgfb", "Endothelial", "TGFBR2 ENG SKIL WWTR1".split()), ("GENE-endo-matrix", "Endothelial", ["SPARC", "MMP2"]),
                      ("GENE-caf-tgfb", "CAF", ["SERPINE1", "SMAD7", "LTBP2"]), ("GENE-caf-ieg", "CAF", "FOS FOSB JUN JUNB IER2 EGR1".split())]:
    res.append(dict(id=gid, location="3.7 gene names", where=c, expected_text=" ".join(genes), match=all(g in gl(c) for g in genes), source="r2/response_signature_genes.csv[set=All3_primary]"))
res.append(dict(id="GENE-endo-tgfb-hallmark", location="3.7", where="Endothelial", expected_text="ENG SKIL WWTR1 are Hallmark TGF-b genes; TGFBR2 is not", match=all(g in hm("Endothelial") for g in ["ENG", "SKIL", "WWTR1"]) and ("TGFBR2" not in hm("Endothelial")), source="r2/response_signature_genes.csv in_hallmark_TGFb (TGFBR2, the receptor, is in the signature but not in the Hallmark set)"))
res.append(dict(id="GENE-caf-tgfb-hallmark", location="3.7", where="CAF", expected_text="SERPINE1 SMAD7 LTBP2 are Hallmark TGF-b genes", match=all(g in hm("CAF") for g in ["SERPINE1", "SMAD7", "LTBP2"]), source="r2/response_signature_genes.csv in_hallmark_TGFb"))
res.append(dict(id="GENE-counts", location="2.6/3.6", where="signature sizes", expected_text="Endo 50; CAF 50; Epi 50; leave-TGF 44/34/47", match=(len(gl("Endothelial")) == 50 and len(gl("CAF")) == 50 and len(gl("Epithelial")) == 50 and 50 - len(hm("Endothelial")) == 44 and 50 - len(hm("CAF")) == 34 and 50 - len(hm("Epithelial")) == 47), source="r2/response_signature_genes.csv"))
# ---- figure source data == analysis CSV
def fsrc(name): return pd.read_csv(F + name)
def figchk(i, fname, flt, fcol, csv, cflt, ccol):
    d = fsrc(fname)
    for k, v in flt.items(): d = d[d[k] == v]
    assert len(d) == 1, (fname, flt, len(d)); a = float(d.iloc[0][fcol]); b = val(csv, cflt, ccol)
    res.append(dict(id=i, location="Figure source data", where=fname, expected_text=f"{fcol}={a:.6g}", match=abs(a - b) < 1e-9, source=f"{csv}[{json.dumps(cflt, ensure_ascii=False)}].{ccol}={b:.6g}"))
for sc_ in ["Endo_response", "CAF_response", "Epi_response", "Endo_abundance", "CAF_abundance"]:
    figchk(f"FIG6B-{sc_}", "fig6B_compartment_rho.csv", {"score": sc_}, "rho", R2c, {"score": sc_}, "rho_TGFb_score")
for sc_ in ["Endo_response", "CAF_response", "Endo_abundance", "CAF_abundance"]:
    figchk(f"FIG6C-uni-{sc_}", "fig6C_response_vs_abundance_cox.csv", {"score": sc_, "model": "univariable"}, "hr", R2c, {"score": sc_}, "uni_hr")
    figchk(f"FIG6C-adj-{sc_}", "fig6C_response_vs_abundance_cox.csv", {"score": sc_, "model": "adjusted (stage + age + histology)"}, "hr", R2c, {"score": sc_}, "mv_hr")
for ex_ in ["z_TGFB", "Endo_response", "CAF_response"]:
    for m_ in ["univariable", "adjusted"]:
        figchk(f"FIG7A-{ex_}-{m_}", "fig7A_cause_specific_cox.csv", {"exposure": ex_, "endpoint": "distant (cause-specific)", "model": m_}, "hr", R2d, {"exposure": ex_, "endpoint": "distant (cause-specific)", "model": m_}, "hr")
    figchk(f"FIG7BC-{ex_}-H", "fig7BC_event_counts.csv", {"exposure": ex_, "group": "High"}, "distant", R2n, {"exposure": ex_, "group": "High"}, "distant") if ex_ in ("z_TGFB", "Endo_response") else None
for ct_ in ["Endothelial", "Fibroblast/CAF", "Epithelial"]:
    figchk(f"FIG3AB-{ct_}", "fig3AB_compartment_means.csv", {"cell_type": ct_, "scope": "all3"}, "mean_TGFB", SCM, {"cell_type": ct_, "scope": "all3"}, "mean_TGFB")
    for sm_ in ["ADC_6", "SCC_4", "SCC_5"]:
        figchk(f"FIG3C-{ct_}-{sm_}", "fig3CD_per_sample.csv", {"cell_type": ct_, "sample": sm_}, "mean_TGFB", SPS, {"cell_type": ct_, "sample": sm_}, "mean_TGFB")
# Fig 1/2 legends: n, events and log-rank p from the figure source data (assert against os_results.csv)
k1 = fsrc("fig1_km_summary.csv")
for ep in ["PFS", "OS"]:
    r = k1[k1.endpoint == ep].iloc[0]
    res.append(dict(id=f"FIG1-{ep}", location="Figure 1 legend", where="Figure 1. Progression-free survival", expected_text=f"n={int(r.n)}, events={int(r.events)}, {int(r.n_high)}/{int(r.n_low)} per group, log-rank p={fp(r.logrank_p)}", match=(int(r.n) == 168 and int(r.events) == 48 and int(r.n_high) == 84 and fp(r.logrank_p) in {"PFS": "0.0045", "OS": "0.014"}[ep] and ("p = " + {"PFS": "0.0045 (A)", "OS": "0.014 (B)"}[ep]) in [p for p in mp if p.startswith("Figure 1.")][0]), source="figs/r3/source_data/fig1_km_summary.csv"))
f2d = fsrc("fig2_forest_pfs_os.csv")
for ep in ["PFS", "OS"]:
    for g_, (n_, ev_) in {"All": (281, 68), "RT+": (168, 48), "RT-": (74, {"PFS": 17, "OS": 14}[ep])}.items():
        d_ = f2d[(f2d.endpoint == ep) & (f2d.group == g_) & (f2d.score == "TGF-β score")]
        res.append(dict(id=f"FIG2-{ep}-{g_}", location="Figure 2 legend", where="Figure 2", expected_text=f"{g_} n={n_}, events={ev_}", match=(len(d_) == 1 and int(d_.iloc[0].n) == n_ and int(d_.iloc[0].events) == ev_), source="results/figures/source_data/fig2_forest_pfs_os.csv"))
# ---- Table 1 (characteristics), recomputed by scripts/table1_characteristics.py
_t1c = pd.read_csv(A + "table1_characteristics.csv").set_index("characteristic")
for _row in mt[0].rows[1:]:
    _cells = [c.text for c in _row.cells]; _lab = _cells[0].strip()
    if _lab in _t1c.index:
        _exp = [str(x) for x in _t1c.loc[_lab].tolist()]
        res.append(dict(id="T1-" + _lab, location="Table 1", where=_lab, expected_text=" | ".join(_exp), match=(_cells[1:] == _exp), source="table1_characteristics.csv"))
r = pd.DataFrame(res)
Path(args.out).parent.mkdir(parents=True, exist_ok=True)
r.to_csv(args.out, index=False)
print(f"{int(r.match.sum())}/{len(r)} matched"); print(r[~r.match].to_string())
