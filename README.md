# Sustained immune dysregulation across long COVID sub-types one year after hospitalisation

Analysis code accompanying the manuscript:

**Sustained immune dysregulation across long COVID sub-types one year after hospitalisation: a longitudinal UK multicentre prospective cohort study.**

**Primary analyst and code author:** Kimon Ntotsis  
Institute for Lung Health, University of Leicester, United Kingdom

**Correspondence:** kimon.ntotsis@leicester.ac.uk

---

## Repository contents

| Script | Manuscript output |
|--------|-------------------|
| `Fatigue_analysis/fatigue_analysis_v2.R` | Figure 1 |
| `Gastrointestinal_analysis/gastrointestinal_analysis_v2.R` | Figure 2 |
| `Cardiopulmonary_analysis/cardiopulmonary_analysis_v2.R` | Figure 3 |
| `Affective_analysis/affective_analysis_v2.R` | Figure 4 |
| `Internal_validation/internal_validation_analysis_v2.R` | Figure 5 and severity results |
| `Temporal_changes/temporal_changes_v2.R` | Formal longitudinal status × visit tests for the eight-protein panel |
| `pca_and_pls_DA/psq_panel_analysis_v2.R` | Supplementary PCA / PLS-DA figures |

---

## Data access

Participant-level Olink and clinical data are held in the **eDRIS/ODAP Scottish National Safe Haven** and cannot be distributed via GitHub. Replace the placeholder file paths in each script with approved Safe Haven paths before running. Some downstream steps (for example, correlation input matrices) require derived datasets generated inside the Safe Haven.

---

## R environment

Analyses were developed over several years; **different R versions were used during the project**. The scripts in this repository were verified using the environment below, which **reproduces all analyses described in the manuscript except GO enrichment** (Sections 16–23 in the phenotype scripts require `clusterProfiler`, `org.Hs.eg.db`, and `enrichplot`, which are not included in the verification run).

```
R version 4.5.2 (2025-10-31)
Platform: aarch64-apple-darwin20
Running under: macOS Tahoe 26.5.1
```

Key attached packages at verification: `caret` 7.0-1, `glmnet` 4.1-10, `dplyr` 1.1.4, `ggplot2` 4.0.0, `mixOmics` 6.32.0, `xgboost` 1.7.11.1, `SHAPforxgboost` 0.2.0, `FactoMineR` 2.15, `elasticnet` 1.3, `mice` 3.18.0, `ComplexHeatmap` 2.26.1, `patchwork` 1.3.2.

Install the same packages (or equivalent versions) before running.

---

## Citation

Please cite the associated publication when using or adapting this code.
