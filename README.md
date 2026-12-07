# Splicing_temp

Working files for the splice-modulator RNA-seq studies (HTT / SMN2, TST11872, TST11955, TST12086, TST12145, TST12188): differential splicing (DSG / dPSI) and differential expression (DEG) results, figures, presentations and code.

Reorganized in December 2026. Exact duplicate files were removed, keeping one copy of each. Every old → new path is listed in [`08_Docs_Notes/reorganization_2026-12/FILE_MOVES.tsv`](08_Docs_Notes/reorganization_2026-12/FILE_MOVES.tsv), and every removed duplicate, with the path of the identical copy that was kept, is in [`REMOVED_DUPLICATES.tsv`](08_Docs_Notes/reorganization_2026-12/REMOVED_DUPLICATES.tsv).

## Layout

| Folder | Contents | Files |
| :--- | :---: | :---: |
| `01_Projects/` | One folder per study: `TST11872`, `TST11955`, `TST12086`, `TST12145`, `TST12188`, plus `Cross_study_summary` and `RNAseq_160_samples_manuscript`. Each has `analysis/`, `individual_compound/`, `samplesheets/` or `code/` as applicable | 350 |
| `02_Analyses/` | Cross-study analyses: `DSG_splicing_offtargets/` (DNAnexus master runs, abs_dPSI 09-28 GM/SH 3vs3 and 4vs4, NEW_DSI 09-19), `DEG/` (09-28 reanalysis, Joon), `Comparison_3vs3_vs_4vs4/`, `PTC518_offtarget_gene_plots/`, `summary_tables/` | 563 |
| `03_Requests/` | Deliverables for specific requests, by date (`2023-04-24`, `2023-05-11`) or requester (`Christina`, `Jessica`) | 97 |
| `04_Presentations/` | Slide decks: `talks/`, `SMN2_analysis/`, `HTT/`, `ZG/`, `ZG_work/` | 183 |
| `05_Figures/` | Stand-alone plots: `selected/`, `plots/`, `04-06_updated/`, `goal_2022/` | 65 |
| `06_Code/` | `R/`, `python/`, `bash/`, `pipelines_qsub/` (leafcutter / MAJIQ / rMATS wrappers), `ggsashimi/`, `tools/` (LeafViz, PacBio), `system_utilities/` | 97 |
| `07_Sample_sheets/` | Sample sheets not tied to a single study | 1 |
| `08_Docs_Notes/` | DNAnexus procedure screenshots, notes, and the reorganization records | 92 |
| `99_Archive/` | Raw screenshots (`temp1-3`, `SShot-back`, `ScreenShot`), personal files, misc | 362 |

## Naming conventions

| Rule | Example |
| :--- | :---: |
| Numbered top-level folders, in reading order | `01_Projects/` … `99_Archive/` |
| No spaces or brackets in names; use `_` | `samplesheet12188 copy.xlsx` → `samplesheet12188_copy.xlsx` |
| Study folders use the study ID | `01_Projects/TST12086/` |
| Cell line + design for result sets | `GM_3vs3`, `SH_4vs4` |
| Dates as `YYYY-MM-DD` when the year is known, `MM-DD` otherwise | `2023-05-25_DSG_summary`, `abs_dPSI_09-28` |
| Scripts get a file extension | `R_code_raw_12188` → `R_code_raw_12188.R` |
| Typos fixed | `Chrisitna` → `Christina`, `DNANenxs` → `DNAnexus` |
