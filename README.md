# CESC-TGFB-RT-analysis

Analysis code and derived result tables for the manuscript

**A TGF-β score is associated with survival in radiotherapy-treated cervical cancer, with the strongest TGF-β response in endothelial cells and fibroblasts**
(submitted to the *Journal of Radiation Research*).

Repository: https://github.com/gourei7755/CESC-TGFB-RT-analysis

## What this repository contains

The study asks whether a TGF-β score (single-sample GSEA of the 54 MSigDB Hallmark TGF-β signaling genes, with the 200-gene Hallmark EMT score as a companion) marks outcome after radiotherapy in
cervical cancer (TCGA-CESC; 281 patients with progression-free survival, of whom 168 received radiotherapy, RT+), and which cells respond to TGF-β
(three treatment-naive tumors of the single-cell data set GSE208653).

* The TGF-β score is associated with shorter progression-free survival (PFS) and overall survival (OS) in RT+ patients, also after adjustment for stage, age, histology and a transcriptional HPV proxy.
  The association is **prognostic, not shown to be predictive**: the TGF-β score × radiotherapy interaction was not significant (p = 0.069).
* In GSE208653 the per-cell TGF-β score is highest in endothelial cells and fibroblasts/CAFs. Compartment response and abundance scores are derived from the single-cell data and tested in the bulk RT+ tumors.
* An independent surgical cohort (GSE44001) is used for a prognostic check; distant progression is analysed exploratorily with cause-specific Cox models and Aalen–Johansen cumulative incidence.

The repository holds analysis code and the derived tables behind every number and figure. It does **not** contain the manuscript, raw expression matrices or any controlled-access data
(see [DATA.md](DATA.md) for how to obtain the public inputs).

## Layout

```
scripts/    analysis code (see the map below)
results/    derived tables and figures, one sub-folder per analysis stage
  master_table.csv, ssgsea_scores.csv      locked TGF-β / EMT (and comparison Hallmark) scores with clinical fields, 294 TCGA-CESC samples
  extended/                                 covariates: age, pathologic stage flag, transcriptional HPV proxy
  gsea/                                     preranked GSEA of the TGF-β score in RT+ tumors (Figure 4)
  reanalysis/ (and tier3/)                  Cox models, stromal (CAF / endothelial marker) scores, mediation, EMT–CAF overlap
  refinement/                               GSE208653 per-cell scores; GSE44001 scores
  rigor/                                    compartment signatures, analytic master table (master_rigor.csv), PFS model sets, interaction, GSE44001 and pan-F-TBRS checks
  analysis/ (and r2/)                       OS, compartment Cox, distant progression, histology, ligand tables; Table 1
  figures/                                  Figures 1–7 and S1–S3 (PNG) and figures/source_data/ (CSV behind every panel)
  verification/number_check_results.csv     result of scripts/verify_numbers.py
data/       NOT in git: downloaded inputs (see DATA.md)
```

## Environment

Python 3.13 (tested), packages in `requirements.txt`:

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Network access is needed for the cBioPortal REST API (TCGA scores and expression), MSigDB (via gseapy) and the GEO / UCSC Xena downloads described in DATA.md.
All scripts are run from the repository root and use paths relative to it (`data/`, `results/`).

## Script → figure / table map

| Paper element | Producing scripts (in order) | Main outputs |
|---|---|---|
| TGF-β / EMT scores, master table (Sections 2.2, 3.1) | `tcga_scores.py`, `tcga_extended_covariates.py` (check: `check_score_recomputation.py`) | `results/master_table.csv`, `results/extended/master_extended.csv` |
| **Table 1** (characteristics) | `table1_characteristics.py` | `results/analysis/table1_characteristics.csv` |
| **Table 2** (PFS Cox models; interaction) | `reanalysis_tier2.py` (HPV-adjusted), `reanalysis_tier3.py` (model set (i), interaction, CAF adjustment), `rigor_pack.py` (model set (iii), 24-month truncation, squamous subgroup, proportional hazards, discrimination), `interaction_forest.py` (RT− and interaction, model set (iii)), `tgfb_adj_xena_caf.py` (Xena CAF adjustment) | `results/reanalysis/`, `results/reanalysis/tier3/`, `results/rigor/task2_interaction.csv`, `task4_*.csv`, `results/analysis/tgfb_adj_xena_caf.csv` |
| **Table 3** and OS results (Section 3.2) | `os_analysis.py`, `deaths_by_rt.py` | `results/analysis/os_results.csv`, `deaths_by_rt.csv` |
| **Figure 1** (Kaplan–Meier, PFS and OS) | `make_figures.py` (uses `reanalysis_tier3.load_analytic`) | `results/figures/Figure1.png`, `source_data/fig1_km_summary.csv` |
| **Figure 2** (forest plots PFS / OS) | `reanalysis_tier3.py`, `os_analysis.py`, `make_figures.py` | `Figure2.png`, `source_data/fig2_forest_pfs_os.csv` |
| **Figure 3** (per-cell scores by compartment, GSE208653) | `run_gse208653_scrna.py` → `sc_align.py` → `sc_response_signatures.py` → `make_figures.py` | `results/refinement/gse208653_cell_obs.csv`, `results/analysis/r2/sc_compartment_mean_scores.csv`, `sc_per_sample_compartment.csv`, `Figure3.png` |
| **Figure 4** (GSEA) | `run_tgfb_gsea.py` → `reanalysis_tier2.py` (step 3) → `make_figures.py` | `results/gsea/gsea_prerank_corr_z_tgfb_rtplus.csv`, `results/reanalysis/step3_gsea_focus_z_TGFB.csv`, `Figure4.png` |
| **Figure 5**, **Supplementary Figure S2** (CAF / endothelial content, adjustment, mediation, EMT–CAF overlap) | `rebuild_inputs.py`, `reanalysis_tier2.py` (step 5), `reanalysis_tier3.py` (steps 2–3), `tgfb_adj_xena_caf.py`, `caf_matrix_compare.py`, `make_figures.py` | `results/reanalysis/step5_*.csv`, `results/reanalysis/tier3/step2_*.csv`, `step3b_*.csv`, `results/analysis/tgfb_adj_xena_caf.csv`, `caf_matrix_compare.csv` |
| **Figure 6**, **Supplementary Figure S3**, **Supplementary Tables S1, S2** (response / abundance scores, sensitivity analyses, histology) | `prep_bulk_matrix.py`, `build_compartment_scores.py`, `sc_signatures.py`, `bulk_scores.py`, `compartment_cox.py`, `extra_sens.py`, `sc_signature_overlap.py`, `sc_response_signatures.py`, `compartment_analysis_bulk.py`, `external_signature.py` (pan-F-TBRS), `make_figures.py` | `results/rtplus_compartment_scores.csv`, `results/rigor/compartment_signatures.json`, `results/analysis/*.csv`, `results/analysis/r2/*.csv`, `results/rigor/task3_external_sig.csv` |
| **Figure 7** (distant progression) | `compartment_analysis_bulk.py` (event coding as in `rigor_pack.py`), `make_figures.py` | `results/analysis/r2/r2_distant*.csv`, `r2_cif_distant.csv`, `Figure7.png` |
| **Supplementary Figure S1**, Section 3.3 (TGF-β ligands) | `sc_tgfb_ligands.py`, `aux_counts.py`, `tgfb_ligand_corr.py`, `compartment_cox.py` | `results/analysis/sc_tgfb_ligands_*.csv`, `tgfb_ligand_bulk_correlations.csv`, `FigureS1.png` |
| GSE44001 prognostic check (Discussion) | `run_gse44001_validation.py` → `external_validation_gse44001.py` | `results/refinement/gse44001_ssgsea_scores.csv`, `results/rigor/task1_gse44001.csv` |
| Number check (every number in the text, tables and supplement) | `verify_numbers.py` | `results/verification/number_check_results.csv` |

`rigor_common.py` holds helpers shared by the `rigor_pack`, `interaction_forest`, `external_signature`, `external_validation_gse44001` and several analysis scripts.
Files named `r2_*` are the tables of the compartment-score analysis (the prefix is historical).

## How to reproduce

**A. Check the numbers and redraw the figures from the shipped tables (minutes).**

```bash
python scripts/rebuild_inputs.py            # small public inputs (Nature 2017 table, 18 stromal and 200 EMT genes from cBioPortal)
python scripts/table1_characteristics.py
python scripts/make_figures.py              # Figures 1–7, S1–S3 and results/figures/source_data/
python scripts/verify_numbers.py --manuscript <manuscript.docx> --tables-dir <folder with Table1-3.docx> --supplement <Supplementary_Data.docx>
```

The verification compares each number in the manuscript text, Tables 1–3 and the Supplementary Data with the value in its source CSV (216 checks; the manuscript files are not part of this repository).

**B. Re-run the analysis from the public inputs (hours; see DATA.md for the downloads).**

```bash
python scripts/rebuild_inputs.py
python scripts/prep_bulk_matrix.py                 # data/cesc_expr_full.parquet (UCSC Xena TPM)
python scripts/run_gse208653_scrna.py              # per-cell scores           -> results/refinement/gse208653_cell_obs.csv
python scripts/sc_align.py                         # aligned AnnData           -> data/geo_screen/GSE208653/gse208653_aligned.h5ad
python scripts/run_gse44001_validation.py          # GSE44001 ssGSEA scores
python scripts/run_tgfb_gsea.py                    # preranked GSEA (Figure 4)
python scripts/reanalysis_tier2.py && python scripts/reanalysis_tier3.py
python scripts/sc_signatures.py && python scripts/bulk_scores.py && python scripts/compartment_cox.py && python scripts/extra_sens.py
python scripts/tgfb_ligand_corr.py && python scripts/caf_matrix_compare.py && python scripts/tgfb_adj_xena_caf.py
python scripts/os_analysis.py && python scripts/deaths_by_rt.py && python scripts/sc_tgfb_ligands.py && python scripts/sc_signature_overlap.py && python scripts/aux_counts.py
python scripts/sc_response_signatures.py && python scripts/compartment_analysis_bulk.py
python scripts/rigor_pack.py && python scripts/interaction_forest.py && python scripts/external_signature.py && python scripts/external_validation_gse44001.py
python scripts/table1_characteristics.py && python scripts/make_figures.py && python scripts/verify_numbers.py ...
```

Everything downstream of the scores reads the **locked** tables in `results/` (`master_table.csv`, `rigor/master_rigor.csv`, `rigor/compartment_signatures.json`, `rtplus_compartment_scores.csv`).
`tcga_scores.py` and `build_compartment_scores.py` write to those paths, so run them with care (for `tcga_scores.py` pass an output folder: `python scripts/tcga_scores.py results_check/`).

### Reproducibility notes

* **ssGSEA gene universe.** ssGSEA ranks all genes of the input matrix, so scores depend slightly on the gene universe. A fresh run of `tcga_scores.py` (7 Hallmark sets, 810 genes) correlates with the locked scores at r = 0.999 (TGF-β and EMT), and the RT+ PFS hazard ratio per 1 SD is 1.64 (1.18–2.28) versus 1.63 (1.17–2.26) for the locked score; `check_score_recomputation.py` prints the comparison.
  The locked scores were computed on a 835-gene universe and are the ones used for every reported number.
* **Compartment response signatures.** Re-deriving the squamous-only CAF response signature with `build_compartment_scores.py` in a current scanpy gives a list that differs from the locked list in one gene at rank 50. The locked lists (`results/rigor/compartment_signatures.json`) are used for all reported numbers;
  all other signatures and all analyses downstream of them reproduce the shipped tables exactly.
* **Single-cell clustering.** Re-running `run_gse208653_scrna.py` gives per-cell scores identical to the shipped table (to 1e-7), but Leiden cluster numbering and the compartment label of about 1% of the cells can differ between scanpy versions; the shipped `gse208653_cell_obs.csv` is the table used for all reported numbers.
* **GSEA.** `run_tgfb_gsea.py` reproduces the NES of every gene set; FDR q-values vary by up to about 0.03 between permutation runs (ties in the ranking).
* `results/rigor/master_rigor.csv` (clinical fields from GDC / cBioPortal merged onto the master table) is shipped as a derived input; it is not rebuilt by a script in this repository.

## Citation

Cite the published article (when available).
