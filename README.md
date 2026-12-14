# BGI_BC

Analysis and figure-generation scripts accompanying the manuscript:

> **Single-cell and spatial transcriptomics resolve bladder cancer epithelial niches uncoupling prognosis and immunotherapy response**  
> Fengpu Fan, Zhichao Tong\*, Ziqi Wang\*, and Di Wang\*

## Repository Contents (Selected Representative Main-Figure Modules)

This repository provides core analytical and visualization scripts covering representative main-figure modules:

- **`Part2_epithelial_metaprograms/`** (related to **Figure 2** & **Figure S1F**)
  - `common_utils.py`: Covariate-adjusted partial Spearman rank correlation, design-matrix helpers, and Benjamini–Hochberg FDR utilities.
  - `01_epi05_regulon_partial_correlation.py`: Sample-unit partial correlation modeling and matched-background null testing linking `Epi03`, `Epi05-C1`, and `Epi05-C2` to DoRothEA transcription factor regulons (`TEAD1`, `SMAD3`, `HIF1A`).
- **`Part3_intercellular_communication/`** (related to **Figures 3–4** & **Figure S3**)
  - `01_cellchat_communication_plots.R`: CellChat v2 network strength/count and ligand–receptor bubble visualization across epithelial and microenvironmental states.
  - `02_scmlnet_four_layer_network.R`: Four-layer directed regulatory network plotting (`Ligand -> Receptor -> TF -> Target gene`) across candidate epithelial–stromal and epithelial–immune axes.
- **`Part5_clinical_survival/`** (related to **Figures 5–6**)
  - `01_clinical_cox_logistic_models.R`: TCGA-BLCA Cox proportional hazards survival modeling, IMvigor210 anti-PD-L1 multivariable logistic regression, and pan-cancer survival forest visualization.

## Data Availability

- **In-house bladder cancer Stereo-seq cohort (18 sections)**: GSA-Human (`HRA008471`, controlled access) and CNGBdb (`CNP0006092`).
- **Public bladder scRNA-seq cohorts (10 cohorts, 87 samples, 602,806 cells)**: `GSE129845`, `GSE130001`, `GSE135337`, `GSE159929`, `GSE169379`, `GSE192575`, `GSE211388`, `GSE222315`, `HRA003620`, and `PRJNA662018`.
- **Public 10x Visium MIBC cohort (22 FFPE sections)**: `GSE319536`.
- **Bulk clinical & pan-cancer cohorts**: TCGA-BLCA and TCGA Pan-Cancer (GDC Data Portal) and IMvigor210 (`IMvigor210CoreBiologies`).

## Usage

Set the local data directory environment variable before running any script:

```bash
export BLCA_DATA_ROOT=/path/to/local/processed_data
```

## Software Environment

- **R (>= 4.3)**: `CellChat`, `survival`, `survminer`, `data.table`, `ggplot2`, `patchwork`, `scales`, `ragg`, `svglite`
- **Python (>= 3.10)**: `numpy`, `pandas`, `scipy`, `statsmodels`

## Contact

For inquiries regarding scripts or processed inputs, please contact the Lead Contact: **Di Wang** (`wangdi6@genomics.cn`).
