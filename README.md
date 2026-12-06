# CoSR analysis code and figure data

This repository contains the R workflows for estimating coordinate-associated spatial rate (CoSR) from spatial gene expression, the Python scripts for constructing manuscript figures, and the result tables for the mouse olfactory bulb and human lung analyses. The first public release is [v1.0](https://github.com/shaopeng-h/CoSR/releases/tag/v1.0). The six assembled PDFs are available in [Main figures](figures/main/).

Run the commands below from the root of your local CoSR checkout (the folder containing this README). The path setup example uses Windows PowerShell.

## Data sources

- **Mouse olfactory bulb.** The Adult Mouse Olfactory Bulb Visium dataset released by 10x Genomics in March 2022 supplies the expression matrix, spatial coordinates and histology image. [10x Genomics dataset](https://www.10xgenomics.com/datasets/adult-mouse-olfactory-bulb-1-standard) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- **Human lung.** Franzén et al. deposited pulmonary fibrosis and control lung Visium data under BioStudies accession S-BSST1410. The record lists CC0. Download `hs_visium_spaceranger_output.zip` for the section-level outputs. The corresponding metadata file is `hs_visium_metadata.tsv`. [BioStudies dataset](https://doi.org/10.6019/S-BSST1410) · [Original study](https://doi.org/10.1038/s41588-024-01819-2)

## Reproduce the analyses

Use Python 3 and R with `Rscript` on your PATH. Install the R packages using [`install_dependencies.R`](install_dependencies.R). Package availability depends on your R version and operating system.

```powershell
Rscript install_dependencies.R
python -m pip install pandas numpy
```

Set `COSR_CODE_ROOT` to the checkout root and `COSR_WORK_ROOT` to the directory containing the experiment inputs. The R scripts write their results under that data root. Use an output location without prior results when rerunning from scratch, because some scripts recreate their output directories.

```powershell
$env:COSR_CODE_ROOT = (Get-Location).Path
# Change the placeholder to the directory that contains the experiment inputs.
$env:COSR_WORK_ROOT = "<data-directory>"
```

### Mouse olfactory bulb

The mouse workflow reads the filtered HDF5 matrix from `data_10x_mOB/` under the data directory, and the tissue positions, scale factors and low-resolution image from `data_10x_mOB/spatial/`.

Run the scripts in the [numbered mouse workflow](analysis/mob_workflow/) in this order.

```powershell
Rscript analysis/mob_workflow/01_10x_mOB_preprocessing.R
Rscript analysis/mob_workflow/02_10x_mOB_multi_bandwidth_CoSR_screening.R
Rscript analysis/mob_workflow/03_10x_Histology_aligned_local_CoSR_v2.R
Rscript analysis/mob_workflow/04_10x_mOB_CoSR_v2_transition_zone_biology_per_module_edge.R
Rscript analysis/mob_workflow/05_10x_mOB_CoSR_vector_gradient_alignment.R
```

The workflow produces results for Figures 2–3. See the released [mouse results](source_data/mob/) and [spot-level CoSR table](source_data/mob/marker_module_CoSR_v2_full.csv).

### Human lung

The lung workflow reads the extracted Space Ranger archive from `data_lung_fibrosis_Franzen/hs_visium_spaceranger_output/` under the data directory. Each section retains its original folder hierarchy, including its `filtered_feature_bc_matrix.h5` and `spatial/` directory. Copy the [bundled metadata](data_lung_fibrosis_Franzen/hs_visium_metadata.tsv) to `data_lung_fibrosis_Franzen/hs_visium_metadata.tsv` under the data directory. To rerun the lung analysis, include the filtered matrix for all 25 sections listed in the metadata.

Run the scripts in the [numbered lung workflow](analysis/lung_workflow/) in this order.

```powershell
Rscript analysis/lung_workflow/01_lung_fibrosis_preprocessing.R
Rscript analysis/lung_workflow/02_lung_fibrosis_program_CoSR_v2.R
Rscript analysis/lung_workflow/03_lung_fibrosis_CoSR_pathological_remodeling_biology.R
```

The workflow produces the [section-level table](source_data/section_level_CoSR_remodeling_metrics_primary.csv), [biological-unit table](source_data/biological_unit_CoSR_remodeling_metrics_primary.csv) and [stage summary](source_data/stage_summary_CoSR_remodeling_primary.csv) used in Figures 4–5.

Using the same paths, after step 03, run 04 for the [gene-set comparison](source_data/real_and_null_program_level_statistics.csv), or run 05 followed by 05b for the spatial results. For Figure 6, complete both groups before running 05c–05e. Output is in `newresults_lung_fibrosis_Franzen/`.

```sh
# Gene-set comparison
Rscript analysis/lung_workflow/04_lung_fibrosis_CoSR_program_specificity_null.R

# Spatial results
Rscript analysis/lung_workflow/05_lung_fibrosis_CoSR_vs_STExplorer_coupling.R
Rscript analysis/lung_workflow/05b_lung_fibrosis_CoSR_coupling_report_refinement_plotfinal.R

# Figure 6 results
Rscript analysis/lung_workflow/05c_Figure6_TD032A_publication_panels.R
Rscript analysis/lung_workflow/05d_Figure6_refine_summary_panels.R
Rscript analysis/lung_workflow/05e_Figure6_finalize_panel_C.R
```

The full R workflow from the HDF5 inputs and the additional lung steps have yet to be verified for this release.

## Build the manuscript figures

### Assemble the publication layouts

The six final PDFs used in the manuscript are in [figures/main/](figures/main/). To regenerate them in the journal layout, run the commands below using the files supplied in this repository. To rebuild a figure from its source files, see [Rebuild Figures 2 to 6](#rebuild-figures-2-to-6).

Install the Arial font family locally, then run:

```bash
python -m pip install numpy pandas scipy matplotlib pillow pymupdf fonttools
python assembly/build_figures.py
```

For Figures 2–6, [assembly/inputs/](assembly/inputs/) contains the authors’ original figures with the panels already arranged. The [assembly script](assembly/build_figures.py) reuses the tissue maps from those figures, redraws statistical panels from the [released tables](source_data/), and formats each figure for publication at 170 mm wide. It draws Figure 1 separately with the [schematic script](assembly/draw_figure1_v18.py).

For supplementary figures, run `python assembly/supplementary_figures.py`. [Supplementary figure script](assembly/supplementary_figures.py)

### Rebuild Figures 2 to 6

The [figure scripts](source_scripts/) save each figure with its maps and plots already arranged. Spacing and label positions may differ from the journal layouts in [figures/main/](figures/main/).

For Figure 2, the [layout script](source_scripts/build_figure2_final_layout.py) combines the [nine source images for A–I](source_data/mob/figure2_panels/) into one PNG. The [text-adjustment script](source_scripts/build_figure2_normal_text.py) uses a widened copy of that image. The step that creates this copy remains unverified. The saved assembly input is [`assembly/inputs/Figure2.png`](assembly/inputs/Figure2.png).

For Figure 3, copy the mouse dataset's `spatial/tissue_lowres_image.png` to `source_data/mob/tissue_lowres_image.png`. Then install the dependencies and run [the Figure 3 script](source_scripts/build_figure3_complete.py). It saves the complete figure as both PNG and PDF.

```bash
python -m pip install numpy pandas scipy matplotlib
python source_scripts/build_figure3_complete.py --input-dir source_data/mob --output-dir outputs/figure3
```

The scripts for [Figure 4](source_scripts/build_figure4_TD013_shared_scale.py), [Figure 5](source_scripts/build_figure5_three_profiles.py) and [Figure 6](source_scripts/build_figure6_complete.py) read the published [summary tables](source_data/) and [section-specific spot metrics](source_data/lung_sections/). To redraw the spatial maps from the released results, you only need the five sections listed below. Copy each section's `spatial/tissue_lowres_image.png` into `source_data/lung_sections/<section ID>/`, alongside the matching CoSR spot-metrics RDS file.

| Manuscript panel | Tissue | Section ID |
| --- | --- | --- |
| Figure 4F left and Figure 5C | TD031 | [V10T03-281-B1](source_data/lung_sections/V10T03-281-B1/) |
| Figure 4F right | TD013 | [V19S23-092-D1](source_data/lung_sections/V19S23-092-D1/) |
| Figure 5D, both maps | TD021A | [V10T03-280-B1](source_data/lung_sections/V10T03-280-B1/) |
| Figure 5E | TD022 | [V10T03-280-D1](source_data/lung_sections/V10T03-280-D1/) |
| Figure 6E–G | TD032A | [V10T03-281-C1](source_data/lung_sections/V10T03-281-C1/) |

For Figure 6E–G, also copy the section's `spatial/tissue_positions_list.csv` and `spatial/scalefactors_json.json` alongside its PNG.

After preparing those inputs, run the commands for the figure you want to rebuild. Each Figure 4–6 script saves a combined PNG and a smaller preview.

```bash
python -m pip install numpy pandas matplotlib pillow pyreadr
python source_scripts/build_figure4_TD013_shared_scale.py --input-dir source_data --out-dir outputs/figure4
python source_scripts/build_figure5_three_profiles.py --input-dir source_data --out-dir outputs/figure5
python source_scripts/build_figure6_complete.py --input-dir source_data --out-dir outputs/figure6
```

The [Figure 6 supporting tables](source_data/figure6_support/) provide section- and biological-unit-level correlations for panel B, stage summaries for C, Jaccard overlap summaries for D and the TD032A map summary for E–G. The scatterplot input [`source_data/Fig6C_reconstructed_source_values.csv`](source_data/Fig6C_reconstructed_source_values.csv) corresponds to panel B in the manuscript.

## Code use

The custom CoSR analysis and plotting code may be used, modified and redistributed for non-commercial research under the terms of the [LICENSE](LICENSE). The source datasets retain the terms stated by their respective providers.
