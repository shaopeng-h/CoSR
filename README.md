# CoSR analysis code and figure data

This repository contains the R workflows for estimating coordinate-associated spatial rate (CoSR) from spatial gene expression, the Python scripts for constructing manuscript figures, and the result tables for the mouse olfactory bulb and human lung analyses. The first public release is [v1.0](https://github.com/shaopeng-h/CoSR/releases/tag/v1.0). The six assembled PDFs are available in [Main figures](figures/main/).

## Repository guide

| File or directory | Role in reproduction |
| --- | --- |
| [`run_upstream.py`](run_upstream.py) | Starts the mouse or lung analysis and checks a newly generated result table. |
| [`install_dependencies.R`](install_dependencies.R) and [`compare_checkpoint.py`](compare_checkpoint.py) | Install the R dependencies and compare an analysis output with the released reference data. |
| [`analysis/mob_workflow/`](analysis/mob_workflow/) and [`analysis/lung_workflow/`](analysis/lung_workflow/) | Numbered R scripts for the mouse and lung experiments, including the downstream lung analyses. |
| [`data_lung_fibrosis_Franzen/hs_visium_metadata.tsv`](data_lung_fibrosis_Franzen/hs_visium_metadata.tsv) | Bundled lung sample metadata used to match the downloaded sections to the experiment. |
| [`source_data/`](source_data/) | Released analysis tables, reference checkpoints and saved inputs for drawing panels. |
| [`source_scripts/`](source_scripts/) | Python scripts for redrawing individual manuscript panels from released results. |
| [`assembly/`](assembly/) and [`figures/main/`](figures/main/) | Figure-layout code and saved assembly inputs, plus the six published PDFs. |

## Data sources

- **Mouse olfactory bulb.** The Adult Mouse Olfactory Bulb Visium dataset released by 10x Genomics in March 2022 supplies the expression matrix, spatial coordinates and histology image. [10x Genomics dataset](https://www.10xgenomics.com/datasets/adult-mouse-olfactory-bulb-1-standard) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- **Human lung.** Franzén et al. deposited pulmonary fibrosis and control lung Visium data under BioStudies accession S-BSST1410. The record lists CC0. Download `hs_visium_spaceranger_output.zip` for the section-level outputs. The corresponding metadata file is `hs_visium_metadata.tsv`. [BioStudies dataset](https://doi.org/10.6019/S-BSST1410) · [Original study](https://doi.org/10.1038/s41588-024-01819-2)

## Reproduce the analyses

Run commands from the root of your CoSR checkout. Use Python 3 and R with `Rscript` on your PATH. Install the R packages using [`install_dependencies.R`](install_dependencies.R). Package availability depends on your R version and operating system.

```powershell
Rscript install_dependencies.R
python -m pip install pandas numpy
```

From the repository root, use [`run_upstream.py`](run_upstream.py) to execute the numbered R scripts listed below. Its second argument is the data directory, which contains the workflow inputs and receives the generated results and `runtime_session.txt`. Use a data directory without existing outputs for that workflow.

### Mouse olfactory bulb

The mouse workflow reads the filtered HDF5 matrix from `data_10x_mOB/` under the data directory, and the tissue positions, scale factors and low-resolution image from `data_10x_mOB/spatial/`.

```powershell
python run_upstream.py mob "<data-directory>"
```

[The mouse workflow](analysis/mob_workflow/) runs these scripts in order.

| Step | Repository script | Analysis |
| --- | --- | --- |
| 01 | [Preprocessing](analysis/mob_workflow/01_10x_mOB_preprocessing.R) | Prepare the Visium expression and spatial data. |
| 02 | [Multi-bandwidth screening](analysis/mob_workflow/02_10x_mOB_multi_bandwidth_CoSR_screening.R) | Screen CoSR across bandwidths. |
| 03 | [Histology-aligned local CoSR](analysis/mob_workflow/03_10x_Histology_aligned_local_CoSR_v2.R) | Calculate local CoSR for marker modules. |
| 04 | [Transition-zone analysis](analysis/mob_workflow/04_10x_mOB_CoSR_v2_transition_zone_biology_per_module_edge.R) | Analyze transitions by module and domain edge. |
| 05 | [Vector–gradient alignment](analysis/mob_workflow/05_10x_mOB_CoSR_vector_gradient_alignment.R) | Compare CoSR vectors with expression gradients. |

Released mouse tables and Figure 2 panel inputs are in [source_data/mob/](source_data/mob/). The workflow generates the analysis panels and data for Figures 2–3. See the figure-building section for rebuilding the manuscript layouts from saved inputs.

### Human lung

The lung workflow reads the extracted Space Ranger archive from `data_lung_fibrosis_Franzen/hs_visium_spaceranger_output/` under the data directory. Each section retains its original folder hierarchy, including its `filtered_feature_bc_matrix.h5` and `spatial/` directory. The runner copies the [bundled metadata](data_lung_fibrosis_Franzen/hs_visium_metadata.tsv) into the input folder if needed and checks that each of the 25 metadata IDs has exactly one filtered matrix.

```powershell
python run_upstream.py lung "<data-directory>"
```

[The lung workflow](analysis/lung_workflow/) starts with these three steps.

| Step | Repository script | Analysis |
| --- | --- | --- |
| 01 | [Preprocessing](analysis/lung_workflow/01_lung_fibrosis_preprocessing.R) | Prepare all 25 sections. |
| 02 | [Program-level CoSR](analysis/lung_workflow/02_lung_fibrosis_program_CoSR_v2.R) | Calculate CoSR by program. |
| 03 | [Pathological remodeling](analysis/lung_workflow/03_lung_fibrosis_CoSR_pathological_remodeling_biology.R) | Summarize remodeling at section and biological-unit levels. |

See the released [section-level table](source_data/section_level_CoSR_remodeling_metrics_primary.csv), [biological-unit table](source_data/biological_unit_CoSR_remodeling_metrics_primary.csv) and [stage summary](source_data/stage_summary_CoSR_remodeling_primary.csv). These outputs provide the basis for much of the analysis in Figures 4–5 and for the downstream analyses below.

#### Continue the lung analyses

Run the downstream scripts with `Rscript` from the repository root. Set `COSR_CODE_ROOT` to the repository root and `COSR_WORK_ROOT` to the data directory containing the outputs from steps 01–03. Run steps 04 and 05 after the upstream run, step 05b after step 05, and follow the order shown for the Figure 6 scripts.

| Step | Script | Inputs and outputs |
| --- | --- | --- |
| 04 | [Program specificity](analysis/lung_workflow/04_lung_fibrosis_CoSR_program_specificity_null.R) | Uses preprocessed expression and results from steps 02–03 to compare observed programs with matched random gene sets. See the [released program-level statistics](source_data/real_and_null_program_level_statistics.csv). |
| 05 | [Epithelial-stress residuals and local senescence–ECM coupling](analysis/lung_workflow/05_lung_fibrosis_CoSR_vs_STExplorer_coupling.R) | Uses step 03 spot metrics and writes section-specific RDS files under `05_CoSR_vs_STExplorer_coupling/spot_metrics_by_sample/`. |
| 05b | [Spatial overlap](analysis/lung_workflow/05b_lung_fibrosis_CoSR_coupling_report_refinement_plotfinal.R) | Uses step 05 results and healthy-control 95th-percentile thresholds to produce section-, biological-unit- and stage-level tables, including Jaccard overlap summaries. |
| 05c–05e | [TD032A panels](analysis/lung_workflow/05c_Figure6_TD032A_publication_panels.R), [summary panels](analysis/lung_workflow/05d_Figure6_refine_summary_panels.R) and [panel C](analysis/lung_workflow/05e_Figure6_finalize_panel_C.R) | Calculates and refines the results used in the Figure 6 panels. |

```bash
Rscript analysis/lung_workflow/04_lung_fibrosis_CoSR_program_specificity_null.R
Rscript analysis/lung_workflow/05_lung_fibrosis_CoSR_vs_STExplorer_coupling.R
Rscript analysis/lung_workflow/05b_lung_fibrosis_CoSR_coupling_report_refinement_plotfinal.R
Rscript analysis/lung_workflow/05c_Figure6_TD032A_publication_panels.R
Rscript analysis/lung_workflow/05d_Figure6_refine_summary_panels.R
Rscript analysis/lung_workflow/05e_Figure6_finalize_panel_C.R
```

Outputs are written under `newresults_lung_fibrosis_Franzen/` in the data directory.

### Check the reproduced results

The runner calls [`compare_checkpoint.py`](compare_checkpoint.py) on the newly generated table. Comparisons use unique keys, matching missing-value positions, a relative tolerance of `1e-6` and an absolute tolerance of `1e-8`.

| Workflow | Checkpoint table | Coverage |
| --- | --- | --- |
| Mouse | [`marker_module_CoSR_v2_full.csv`](source_data/mob/marker_module_CoSR_v2_full.csv) | 28,440 spot, program and bandwidth rows. Compared columns include both vector components, magnitude, program score and local R-squared. |
| Lung | [`biological_unit_CoSR_remodeling_metrics_primary.csv`](source_data/biological_unit_CoSR_remodeling_metrics_primary.csv) | 170 biological-unit and program rows. Four metrics from step 03 are compared. |

To check a saved result, run `python compare_checkpoint.py` with the dataset name (`mob` or `lung`) and the path to its new CSV. Both comparison commands were tested against the archived reference tables. End-to-end R runs from the downloaded HDF5 matrices and independent reruns of the documented downstream lung commands remain unverified for this release.

## Build the manuscript figures

### Redraw individual panels

The [panel scripts](source_scripts/) use the published results in [source data](source_data/). For Figure 2, use the [layout script](source_scripts/build_figure2_final_layout.py) and [text-adjustment script](source_scripts/build_figure2_normal_text.py) with the [released panel inputs](source_data/mob/figure2_panels/). The conversion to the widened intermediate image remains unverified. The saved assembly input is [`assembly/inputs/Figure2.png`](assembly/inputs/Figure2.png).

For Figure 3, copy the mouse dataset's `spatial/tissue_lowres_image.png` to `source_data/mob/tissue_lowres_image.png`. After installing the panel dependencies, run [the Figure 3 script](source_scripts/build_figure3_complete.py) from the repository root.

```bash
python source_scripts/build_figure3_complete.py --input-dir source_data/mob --output-dir outputs/figure3
```

The scripts for [Figure 4](source_scripts/build_figure4_TD013_shared_scale.py), [Figure 5](source_scripts/build_figure5_three_profiles.py) and [Figure 6](source_scripts/build_figure6_complete.py) read the published [summary tables](source_data/) and [section-specific spot metrics](source_data/lung_sections/). To redraw the spatial maps, copy each listed section's `spatial/tissue_lowres_image.png` into `source_data/lung_sections/<section ID>/`, alongside the matching CoSR spot-metrics RDS file.

| Manuscript panel | Tissue | Section ID |
| --- | --- | --- |
| Figure 4F left and Figure 5C | TD031 | [V10T03-281-B1](source_data/lung_sections/V10T03-281-B1/) |
| Figure 4F right | TD013 | [V19S23-092-D1](source_data/lung_sections/V19S23-092-D1/) |
| Figure 5D, both maps | TD021A | [V10T03-280-B1](source_data/lung_sections/V10T03-280-B1/) |
| Figure 5E | TD022 | [V10T03-280-D1](source_data/lung_sections/V10T03-280-D1/) |
| Figure 6E–G | TD032A | [V10T03-281-C1](source_data/lung_sections/V10T03-281-C1/) |

For Figure 6E–G, also copy the section's `spatial/tissue_positions_list.csv` and `spatial/scalefactors_json.json` alongside its PNG. The [Figure 6 supporting tables](source_data/figure6_support/) provide section- and biological-unit-level correlations for panel B, stage summaries for C, Jaccard overlap summaries for D and the TD032A map summary for E–G. The scatterplot input [`source_data/Fig6C_reconstructed_source_values.csv`](source_data/Fig6C_reconstructed_source_values.csv) corresponds to panel B in the manuscript.

### Assemble the publication layouts

Install the Arial font family locally and run these commands from the repository root.

```bash
python -m pip install numpy pandas scipy matplotlib pillow pymupdf fonttools
python assembly/build_figures.py
```

[The assembly script](assembly/build_figures.py) uses [saved assembly inputs](assembly/inputs/) and [released summary and spot-level tables](source_data/). It writes six 170 mm-wide PDFs to [figures/main/](figures/main/). Figure 1 uses the [deterministic schematic script](assembly/draw_figure1_v18.py). The tissue-map assembly preserves the source field pixels, including the percentage annotations in the saved Figure 5 tiles.

Run `python assembly/supplementary_figures.py` with the [supplementary figure script](assembly/supplementary_figures.py). Supplementary Figure 1 uses the original map sheet. Supplementary Figures 2 and 3 use the per-spot alignment values and the observed and matched random program tables, respectively. Supplementary Figure 3 uses 18 equal-width bins shared by the four programs in each row.

## Code use

The custom CoSR analysis and plotting code may be used, modified and redistributed for non-commercial research under the terms of the [LICENSE](LICENSE). The source datasets retain the terms stated by their respective providers.
