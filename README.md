# ExpandPD RNA-seq Analysis Scripts

This repository contains the analysis scripts used for the ExpandPD RNA-seq workflow.

Only source code and lightweight documentation should be committed. Raw data, intermediate R objects, result tables, plots, reports, archives, and other generated files are intentionally excluded from version control.

## Repository Policy

The repository is configured to track only:

- `Codes/*.R`
- `Codes/*.Rmd`
- `Codes/*.qmd`
- `README.md`
- `.gitignore`

The following are not tracked:

- raw or processed sequencing data;
- Salmon quantification outputs;
- metadata spreadsheets;
- RDS objects;
- DESeq2 result objects;
- generated tables;
- plots and figures;
- PDF/DOCX reports;
- zip archives;
- operating system files such as `.DS_Store`;
- R session files such as `.Rhistory` and `.RData`.

This avoids committing sensitive or heavy analysis outputs and keeps the repository focused on reproducible code.

## Expected Local Directory Structure

The scripts expect the following local folders when running the analysis:

```text
Codes/
Objects/
Plots/
Tables/
Results/
```

Only `Codes/` is intended to be version-controlled. The other folders are local working directories for data, intermediate objects, figures, organized results, and reports.

## Main Workflow

The analysis scripts are numbered in approximate execution order:

```text
Codes/00_objects_organize.R
Codes/01_lecture_screening.R
Codes/02_deseq2.R
Codes/02a_pca.R
Codes/02b_volcano.R
Codes/02c_barrplot.R
Codes/02d_heatmap.R
Codes/03_ssGSEA.R
Codes/04_revised_analysis_after_meeting.R
Codes/05_organize_revised_outputs.R
Codes/06_focused_target_gene_heatmap_zscore.R
Codes/06_generate_revised_report_after_meeting.Rmd
Codes/07_regenerate_facet_plots.R
Codes/07_render_revised_report_after_meeting.R
Codes/08_generate_deg_donutplots.R
Codes/08_generate_deg_donutplots_CORRECTED.R
Codes/08_render_formatted_revised_report.R
Codes/09_regenerate_volcano_xfixed.R
```

The revised analysis is centered on:

- excluding D18 and D20 from downstream analyses;
- rebuilding DESeq2 objects after filtering;
- analyzing HPMC and HMEC1 separately;
- running the contrasts:
  - ShortTermPD vs Control;
  - LongTermPD vs Control;
  - LongTermPD vs ShortTermPD;
- generating PCA, volcano plots, DEG summaries, heatmaps, ssGSEA results, and focused ExpandPD target-gene figures.

## Data Availability

Data and generated outputs are not stored in this repository. To rerun the workflow, place the required local input files under `Objects/` using the paths expected by the scripts, for example:

```text
Objects/metadata.xlsx
Objects/samples.rds
Objects/counts_df.rds
Objects/tx2gene.rds
Objects/quants/
```

Generated outputs are written locally to:

```text
Objects/revised_analysis/
Plots/revised_analysis/
Tables/revised_analysis/
Results/revised_analysis/
```

These folders are ignored by Git.

## Reproducibility Notes

The scripts were developed for an R/Bioconductor RNA-seq workflow using packages such as:

- `DESeq2`
- `tximport`
- `readxl`
- `tidyverse`
- `ggplot2`
- `ggrepel`
- `ComplexHeatmap`
- `GSVA`
- `msigdbr`
- `openxlsx`
- `officer`
- `flextable`

Install the required R packages locally before running the scripts.

## Version Control Notes

Before committing, verify that only scripts and documentation are staged:

```bash
git status --short
```

If data, plots, tables, reports, or archives appear in `git status`, do not commit them. Update `.gitignore` if a new generated file type needs to be excluded.
