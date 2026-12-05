# CoSR analysis code and figure data

This is the first public release (v1.0) of the code and figure data accompanying the CoSR manuscript. It contains R workflows for estimating CoSR from spatial gene expression, Python scripts for constructing figure panels, and the result tables used in the mouse olfactory bulb and human lung analyses.

## Getting started

| To | Start here |
| --- | --- |
| View the six manuscript figures | [Main figures](figures/main/) |
| Rebuild their final layout | Run the assembly command below from the directory containing this README. |
| Redraw individual panels from saved results | See [Panel construction](#panel-construction) and the [panel scripts](source_scripts/). |
| Recalculate CoSR from filtered expression matrices | Follow [UPSTREAM.md](UPSTREAM.md) for input placement, R dependencies, commands and numerical checks. |

## Data sources

**Mouse olfactory bulb.** The expression matrix, spatial coordinates and histology image come from the Adult Mouse Olfactory Bulb Visium dataset released by 10x Genomics in March 2022 under CC BY 4.0. The manuscript figures overlay program scores, regions or CoSR results on the source image. [10x Genomics dataset](https://www.10xgenomics.com/datasets/adult-mouse-olfactory-bulb-1-standard) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

For Figure 3, copy the mouse dataset’s `spatial/tissue_lowres_image.png` to `source_data/mob/tissue_lowres_image.png` before running the panel script.

**Human lung.** Franzén et al. deposited the human pulmonary fibrosis and control lung Visium data in BioStudies under accession S-BSST1410. The dataset record lists CC0. Download `hs_visium_spaceranger_output.zip` for the section-level Space Ranger outputs and `hs_visium_metadata.tsv` for the sample metadata. The lung panels in Figures 4–6 show CoSR study results over the deposited H&E images. [BioStudies dataset](https://doi.org/10.6019/S-BSST1410) · [Original study](https://doi.org/10.1038/s41588-024-01819-2)

### Lung images for Figures 4–6

To redraw the spatial panels, locate each section in the downloaded Space Ranger archive. Copy its `spatial/tissue_lowres_image.png` to `source_data/lung_sections/<section ID>/tissue_lowres_image.png`, alongside the matching CoSR spot-metrics RDS file. Keep the section ID in the folder name so the five images can share the same filename.

| Manuscript panel | Tissue | Section ID |
| --- | --- | --- |
| Figure 4F left and Figure 5C | TD031 | V10T03-281-B1 |
| Figure 4F right | TD013 | V19S23-092-D1 |
| Figure 5D, both maps | TD021A | V10T03-280-B1 |
| Figure 5E | TD022 | V10T03-280-D1 |
| Figure 6E–G | TD032A | V10T03-281-C1 |

For Figure 6E–G, place the same section’s `spatial/tissue_positions_list.csv` and `spatial/scalefactors_json.json` alongside its PNG. These five sections cover the illustrated fields. To rerun the upstream lung analysis, use all 25 sections as described in [UPSTREAM.md](UPSTREAM.md).

## Assemble the main figures

Run these commands from the repository root. The assembly script writes the six PDFs to `figures/main/`.

```sh
python -m pip install numpy pandas scipy matplotlib pillow pymupdf fonttools
python assembly/build_figures.py
```

Install the Arial font family locally before running the layout scripts. Figure 1 uses the original deterministic schematic. Figures 2–6 use released summary and spot-level CSV files for the statistical plots and map regions from the saved v1.0 assembly inputs for the tissue panels. The figure-formatting revision preserves the original tissue-field pixels, including the small percentage annotations embedded in the saved Figure 5 tiles. The width of the final PDFs is 170 mm.

To generate the supplementary artwork, run `python assembly/supplementary_figures.py`. Supplementary Figure 1 uses a lossless copy of the original map sheet. Supplementary Figures 2 and 3 use the per-spot alignment values and the real and matched random program tables, respectively. Supplementary Figure 3 uses 18 equal-width bins shared by all four programs within each row.


## Panel construction

- **Figure 2.** Separate scripts handle the panel layout and text adjustment. The intermediate conversion to the widened image used for text adjustment remains unverified. The final assembly input is supplied in `assembly/inputs/Figure2.png`.
- **Figure 3.** From the repository root, run `python source_scripts/build_figure3_complete.py --input-dir source_data/mob --output-dir outputs/figure3` after installing the panel script’s dependencies.
- **Figures 4–6.** The panel scripts read summary tables from `source_data/` and section-specific inputs from `source_data/lung_sections/`. The final manuscript layout is produced by the assembly step above.
- **Figure 6 supporting values.** [Supporting tables](source_data/figure6_support/) provide section- and biological-unit-level correlations for panel B, stage summaries for C, Jaccard overlap summaries for D, and the TD032A map summary for E–G. The scatterplot input named `source_data/Fig6C_reconstructed_source_values.csv` corresponds to panel **B** in the manuscript.

The upstream runner covers mouse steps 01–05 and lung steps 01–03. Reference-table comparisons are available. An end-to-end rerun from the original HDF5 matrices has yet to be verified for this package.

## Matched-null analysis data

[Program-level statistics](source_data/real_and_null_program_level_statistics.csv) contain the observed and matched random gene-set results used to evaluate program specificity.

## Code use

The custom CoSR analysis and plotting code may be used, modified and redistributed for non-commercial research under the terms of the [LICENSE](LICENSE). The source datasets retain the terms stated by their respective providers.

