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
The mouse run executes steps 01–05. The lung run executes steps 01–03 through normalized ECM burden/remodeling summaries. Steps 04 and 05 and subsequent lung specificity and coupling analyses are available in analysis/lung_workflow; these require separate verification. Paths for each run are supplied through COSR_CODE_ROOT and COSR_WORK_ROOT. Record the package versions actually used on your machine. Dependency installation depends on your R version, operating system and available package builds.

## Acceptance checks
The runner compares newly produced tables with the archived reference inputs by unique keys, including identical missing-value positions. The mouse checkpoint covers 28,440 spot/program/bandwidth rows; checked columns include both vector components, magnitude, program score and local R-squared. The lung checkpoint covers 170 biological-unit/program rows and four metrics. Numeric tolerance is relative 1e-6 and absolute 1e-8. A passing checkpoint applies to the listed columns. For a saved newly computed table, run compare_checkpoint.py with the dataset name and the table's path.

## Verification status
Both comparison commands were exercised on the archived reference tables. The R computations and dependency installation have not been run in this preparation environment: Rscript and the original HDF5 matrices are absent.
