# CoSR analysis code and figure data

This repository contains the R workflows for estimating coordinate-associated spatial rate (CoSR) from spatial gene expression, the Python scripts for constructing manuscript figures, and the result tables for the mouse olfactory bulb and human lung analyses. The first public release is [v1.0](https://github.com/shaopeng-h/CoSR/releases/tag/v1.0). The six assembled PDFs are available in [Main figures](figures/main/).

## Data sources

- **Mouse olfactory bulb.** The Adult Mouse Olfactory Bulb Visium dataset released by 10x Genomics in March 2022 supplies the expression matrix, spatial coordinates and histology image. [10x Genomics dataset](https://www.10xgenomics.com/datasets/adult-mouse-olfactory-bulb-1-standard) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- **Human lung.** Franzén et al. deposited pulmonary fibrosis and control lung Visium data under BioStudies accession S-BSST1410. The record lists CC0. Download `hs_visium_spaceranger_output.zip` for the section-level outputs. The corresponding metadata file is `hs_visium_metadata.tsv`. [BioStudies dataset](https://doi.org/10.6019/S-BSST1410) · [Original study](https://doi.org/10.1038/s41588-024-01819-2)

## Reproduce the analyses

Use Python 3 and R with `Rscript` on your PATH. Run the commands from the repository root. Use a fresh working directory for your inputs and results. The examples use `D:/CoSR_check`. The runner stops if the selected workflow's processed-data or results directory already exists because historical stages can replace their output directories.

```powershell
Rscript install_dependencies.R
python -m pip install pandas numpy
```

R package availability depends on your R version and operating system. The runner sets `COSR_CODE_ROOT` and `COSR_WORK_ROOT` for the analysis scripts and records the R session in `runtime_session.txt` in the working directory.

### Mouse olfactory bulb

Place the filtered HDF5 expression matrix in `D:/CoSR_check/data_10x_mOB/`. Put the tissue positions file, `scalefactors_json.json` and `tissue_lowres_image.png` directly in its `spatial/` subdirectory.

```powershell
python run_upstream.py mob D:/CoSR_check
```

The runner executes [mouse steps 01–05](analysis/mob_workflow/) in order. These cover preprocessing, multi-bandwidth CoSR screening, histology-aligned local CoSR, transition-zone analysis by module and edge, and CoSR vector–gradient alignment. The workflow generates the analysis panels and data for Figures 2–3. See the figure-building section for rebuilding the manuscript layouts from saved inputs.

### Human lung

Extract the Space Ranger archive under `D:/CoSR_check/data_lung_fibrosis_Franzen/hs_visium_spaceranger_output/`. Preserve the sample directories and the original folder hierarchy, including each section's `filtered_feature_bc_matrix.h5` and `spatial/` directory. The runner copies the bundled metadata into the input folder if needed and checks that each of the 25 metadata IDs has exactly one filtered matrix.

```powershell
python run_upstream.py lung D:/CoSR_check
```

The runner executes [lung steps 01–03](analysis/lung_workflow/). It preprocesses all 25 sections, computes program-level CoSR and summarizes pathological remodeling at the biological-unit level. These outputs provide the basis for much of the analysis in Figures 4–5 and for the downstream analyses below.

#### Continue the lung analyses

Use the same workspace containing the outputs from steps 01–03. Set the paths in the same PowerShell session, then run the relevant R scripts from the repository root.

```powershell
$env:COSR_CODE_ROOT = (Get-Location).Path
$env:COSR_WORK_ROOT = "D:/CoSR_check"
```

| Step | Script | Inputs and outputs |
| --- | --- | --- |
| 04 | [Program specificity](analysis/lung_workflow/04_lung_fibrosis_CoSR_program_specificity_null.R) | Uses preprocessed expression and results from steps 02–03 to compare observed programs with matched random gene sets. See the [released program-level statistics](source_data/real_and_null_program_level_statistics.csv). |
| 05 | [Epithelial-stress residuals and local senescence–ECM coupling](analysis/lung_workflow/05_lung_fibrosis_CoSR_vs_STExplorer_coupling.R) | Uses step 03 spot metrics and writes section-specific RDS files under `05_CoSR_vs_STExplorer_coupling/spot_metrics_by_sample/`. |
| 05b | [Spatial overlap](analysis/lung_workflow/05b_lung_fibrosis_CoSR_coupling_report_refinement_plotfinal.R) | Uses step 05 results and healthy-control 95th-percentile thresholds to produce section-, biological-unit- and stage-level tables, including Jaccard overlap summaries. |
| 05c–05e | [Figure 6 analyses](analysis/lung_workflow/) | Calculates and refines the results used in the Figure 6 panels. |

For example, run `Rscript analysis/lung_workflow/04_lung_fibrosis_CoSR_program_specificity_null.R` for step 04. Outputs are written under `newresults_lung_fibrosis_Franzen/` in the working directory.

### Check the reproduced results

The runner calls `compare_checkpoint.py` on the newly generated table. Comparisons use unique keys, matching missing-value positions, a relative tolerance of `1e-6` and an absolute tolerance of `1e-8`.

| Workflow | Checkpoint table | Coverage |
| --- | --- | --- |
| Mouse | `marker_module_CoSR_v2_full.csv` | 28,440 spot, program and bandwidth rows. Compared columns include both vector components, magnitude, program score and local R-squared. |
| Lung | `biological_unit_CoSR_remodeling_metrics_primary.csv` | 170 biological-unit and program rows. Four metrics from step 03 are compared. |

To check a saved result, run `python compare_checkpoint.py` with the dataset name (`mob` or `lung`) and the path to its new CSV. Both comparison commands were tested against the archived reference tables. End-to-end R runs from the downloaded HDF5 matrices and independent reruns of the documented downstream lung commands remain unverified for this release.

## Build the manuscript figures

### Redraw individual panels

The [panel scripts](source_scripts/) use the published results in [source data](source_data/). For Figure 2, the layout and text-adjustment scripts are separate. The conversion to the widened intermediate image remains unverified. The saved assembly input is `assembly/inputs/Figure2.png`.

For Figure 3, copy the mouse dataset's `spatial/tissue_lowres_image.png` to `source_data/mob/tissue_lowres_image.png`. After installing the panel dependencies, run this command from the repository root.

```bash
python source_scripts/build_figure3_complete.py --input-dir source_data/mob --output-dir outputs/figure3
```

For Figures 4–6, the panel scripts read summary tables from `source_data/` and section-specific inputs from `source_data/lung_sections/`. To redraw the spatial maps, copy each listed section's `spatial/tissue_lowres_image.png` into `source_data/lung_sections/<section ID>/`, alongside the matching CoSR spot-metrics RDS file.

| Manuscript panel | Tissue | Section ID |
| --- | --- | --- |
| Figure 4F left and Figure 5C | TD031 | V10T03-281-B1 |
| Figure 4F right | TD013 | V19S23-092-D1 |
| Figure 5D, both maps | TD021A | V10T03-280-B1 |
| Figure 5E | TD022 | V10T03-280-D1 |
| Figure 6E–G | TD032A | V10T03-281-C1 |

For Figure 6E–G, also copy the section's `spatial/tissue_positions_list.csv` and `spatial/scalefactors_json.json` alongside its PNG. The [Figure 6 supporting tables](source_data/figure6_support/) provide section- and biological-unit-level correlations for panel B, stage summaries for C, Jaccard overlap summaries for D and the TD032A map summary for E–G. The scatterplot input `source_data/Fig6C_reconstructed_source_values.csv` corresponds to panel B in the manuscript.

### Assemble the publication layouts

Install the Arial font family locally and run these commands from the repository root.

```bash
python -m pip install numpy pandas scipy matplotlib pillow pymupdf fonttools
python assembly/build_figures.py
```

The assembly script uses the saved assembly inputs and released summary and spot-level tables. It writes six 170 mm-wide PDFs to [figures/main/](figures/main/). Figure 1 uses the original deterministic schematic. The tissue-map assembly preserves the source field pixels, including the percentage annotations in the saved Figure 5 tiles.

Run `python assembly/supplementary_figures.py` to generate the supplementary figures. Supplementary Figure 1 uses the original map sheet. Supplementary Figures 2 and 3 use the per-spot alignment values and the observed and matched random program tables, respectively. Supplementary Figure 3 uses 18 equal-width bins shared by the four programs in each row.

## Code use

The custom CoSR analysis and plotting code may be used, modified and redistributed for non-commercial research under the terms of the [LICENSE](LICENSE). The source datasets retain the terms stated by their respective providers.
