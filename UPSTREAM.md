# Recalculate CoSR from filtered expression counts
Use Python 3, R with Rscript on PATH, and a new working directory. Keep the original experiment untouched: several historical stages replace their output directories. The runner refuses to start when previous outputs are present. Run commands from the extracted repository folder.

## Input data
Mouse olfactory bulb: download the filtered HDF5 matrix and spatial outputs from [Adult Mouse Olfactory Bulb](https://www.10xgenomics.com/datasets/adult-mouse-olfactory-bulb-1-standard) (March 2022 release). Place one filtered H5 in WORK/data_10x_mOB, with tissue positions, scalefactors_json.json and tissue_lowres_image.png directly in WORK/data_10x_mOB/spatial.
Human lung: [Franzén et al., human BioStudies record S-BSST1410](https://doi.org/10.6019/S-BSST1410). Extract the human Space Ranger outputs under WORK/data_lung_fibrosis_Franzen/hs_visium_spaceranger_output. Preserve each sample ID's directory, its filtered_feature_bc_matrix.h5 and corresponding spatial directory. Preserve the public dataset folder hierarchy inside each sample. The matching hs_visium_metadata.tsv is included and copied to the input folder by the runner if absent. Existing downloaded inputs can be copied instead of downloaded again.

## Commands (Windows PowerShell)
Use a fresh directory for the downloaded inputs. The examples use D:/CoSR_check as WORK.
```powershell
Rscript install_dependencies.R
python -m pip install pandas numpy
python run_upstream.py mob D:/CoSR_check
python run_upstream.py lung D:/CoSR_check
```
The mouse run executes steps 01–05. Paths for each run are supplied through COSR_CODE_ROOT and COSR_WORK_ROOT. Record the package versions actually used on your machine. Dependency installation depends on your R version, operating system and available package builds.

## Human lung analysis

### Check the biological-unit summary (steps 01–03)

The lung command above processes the 25 sections and compares the newly generated `biological_unit_CoSR_remodeling_metrics_primary.csv` with the archived table in `source_data/`. See **Acceptance checks** below for the columns and tolerance.

### Run the downstream R analyses

Use the workspace containing the outputs from steps 01–03. From the repository root, set both paths in the same PowerShell session before running the relevant scripts:

```powershell
$env:COSR_CODE_ROOT = (Get-Location).Path
$env:COSR_WORK_ROOT = "D:/CoSR_check"
```

Replace the example workspace with the directory used for your lung run. Each command below runs the indicated analysis. Output directories are under `newresults_lung_fibrosis_Franzen/` in that workspace.

| Analysis | Command from the repository root | Inputs and outputs |
| --- | --- | --- |
| Program specificity | `Rscript analysis/lung_workflow/04_lung_fibrosis_CoSR_program_specificity_null.R` | Uses preprocessed expression and step 02–03 results to compare the real programs with matched random gene sets. The output includes `real_and_null_program_level_statistics.csv`. |
| Epithelial-stress residual and local senescence–ECM coupling | `Rscript analysis/lung_workflow/05_lung_fibrosis_CoSR_vs_STExplorer_coupling.R` | Reads step 03 spot metrics, computes epithelial-stress residuals and coupling, and writes section-specific RDS files under `05_CoSR_vs_STExplorer_coupling/spot_metrics_by_sample/`. |
| Spatial overlap at the healthy-control 95th-percentile thresholds | `Rscript analysis/lung_workflow/05b_lung_fibrosis_CoSR_coupling_report_refinement_plotfinal.R` | Uses the step 05 results. The `05b_CoSR_coupling_report_refinement/tables/` directory contains `section_level_HC95_spatial_overlap.csv`, `biological_unit_HC95_spatial_overlap.csv` and `stage_summary_HC95_spatial_overlap.csv`, including Jaccard overlap summaries. |

For Figure 6, the downstream R scripts prefixed `05c`, `05d` and `05e` contain the panel calculations and refinements. For the correspondence between those results and the final manuscript panels, see [Figure 6 supporting values in the README](README.md#panel-construction). The automated acceptance check below covers the step 03 lung summary. The downstream commands are documented here from the scripts and have not been independently rerun for this guide.

## Acceptance checks
The runner compares newly produced tables with the archived reference inputs by unique keys, including identical missing-value positions. The mouse checkpoint covers 28,440 spot/program/bandwidth rows; checked columns include both vector components, magnitude, program score and local R-squared. The lung checkpoint covers 170 biological-unit/program rows and four metrics. Numeric tolerance is relative 1e-6 and absolute 1e-8. A passing checkpoint applies to the listed columns. For a saved newly computed table, run compare_checkpoint.py with the dataset name and the table's path.

## Verification status
Both comparison commands were exercised on the archived reference tables. The R computations and dependency installation have not been run in this preparation environment: Rscript and the original HDF5 matrices are absent.
