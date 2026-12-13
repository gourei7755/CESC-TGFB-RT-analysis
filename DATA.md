# Data

`data/` is not tracked in git. Create it locally (scripts expect paths relative to the repository root). Derived tables that back every number and figure in the paper are in `results/`;
the downloads below are only needed to re-run the upstream steps (see README.md, route B).

Nothing in this repository is controlled-access: TCGA data used here are open-access derived values (cBioPortal PanCancer Atlas, UCSC Xena / GDC hub), and GEO series are public.

## TCGA-CESC (cervical squamous cell carcinoma and endocervical adenocarcinoma)

| What | Source | Used by | Local file |
|---|---|---|---|
| Clinical data (radiotherapy, PFS / OS / DFS, age, stage, histology) and RNA-seq v2 mRNA median z-scores, study `cesc_tcga_pan_can_atlas_2018` | cBioPortal REST API https://www.cbioportal.org/api (PanCancer Atlas, 2018) | `tcga_scores.py`, `tcga_extended_covariates.py`, `rebuild_inputs.py`, `reanalysis_tier2.py`, `run_tgfb_gsea.py` | fetched on demand; cached in `data/*.parquet` |
| Full-transcriptome expression, TPM (log2 scale) | UCSC Xena GDC hub: `TCGA-CESC.star_tpm.tsv.gz` and `gencode.v36.annotation.gtf.gene.probemap` from https://gdc-hub.s3.us-east-1.amazonaws.com/download/ | `prep_bulk_matrix.py` | `data/raw_bulk/` → `data/cesc_expr_full.parquet` |
| TCGA 2017 clinical stage / molecular HPV table | Cancer Genome Atlas Research Network, Nature 543:378–384 (2017), Supplementary Table 1 (zip checksum is verified) | `rebuild_inputs.py` | `data/tcga_cesc_nature2017_hpv.csv` |
| New tumor events (distant vs locoregional progression), GDC clinical supplement | GDC (https://portal.gdc.cancer.gov/), project TCGA-CESC | merged into `results/rigor/master_rigor.csv` (shipped; not rebuilt by a script here) | — |

Run `python scripts/rebuild_inputs.py` to create `tcga_cesc_nature2017_hpv.csv`, `cesc_expr_stromal_genes.parquet` (18 CAF / endothelial marker genes) and `cesc_expr_emt_genes.parquet` (Hallmark EMT genes).

## GSE208653 (single-cell RNA-seq, three treatment-naive cervical cancers)

https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208653 — download `GSE208653_RAW.tar` (suppl.), extract the 10x files of GSM6360686 (SCC_4), GSM6360687 (SCC_5) and GSM6360688 (ADC_6) into:

```text
data/geo_screen/GSE208653/
  GSM6360686_SCC_4.{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz}
  GSM6360687_SCC_5.{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz}
  GSM6360688_ADC_6.{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz}
```

`run_gse208653_scrna.py` writes `results/refinement/gse208653_cell_obs.csv`; `sc_align.py` builds `gse208653_aligned.h5ad` in the same folder (not tracked).

## GSE44001 (n = 300, early-stage cervical cancer, radical hysterectomy; disease-free survival)

https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44001 (platform GPL14951)

```text
data/geo_screen/GSE44001_series_matrix.txt.gz     # https://ftp.ncbi.nlm.nih.gov/geo/series/GSE44nnn/GSE44001/matrix/
data/geo_screen/GPL14951_annot_raw.txt.gz         # gzip of the platform SOFT text:
                                                  # https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL14951&targ=self&form=text&view=full
```

`run_gse44001_validation.py` builds the gene matrix and the ssGSEA scores (`results/refinement/gse44001_ssgsea_scores.csv`).

## MSigDB

Hallmark (`h.all`) and Reactome (`c2.cp.reactome`) gene sets, version 2023.2.Hs, are downloaded through `gseapy.Msigdb()` at run time.

## Expected `data/` after a full run

```text
data/raw_bulk/                      Xena TPM and probe map
data/cesc_expr_full.parquet         genes x samples (59,427 x 304)
data/tcga_cesc_nature2017_hpv.csv
data/cesc_expr_stromal_genes.parquet, data/cesc_expr_emt_genes.parquet, data/cesc_expr_hallmark_reactome.parquet, data/cesc_expr_genes_v2.parquet
data/geo_screen/GSE208653/…         10x matrices (+ gse208653_aligned.h5ad)
data/geo_screen/GSE44001_series_matrix.txt.gz, GPL14951_annot_raw.txt.gz
```
