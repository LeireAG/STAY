# STAY

Code for the study **"Adapting spatial transcriptomics to FFPE tissue sections prepared with routine histology workflows in clinical settings"**. STAY stands for Spatial Transcriptomics with Advanced tissue preparation for preserved data Yield: Visium CytAssist FFPE on in-house breast cancer sections.

## Repository structure

```
code/
  preprocessing/     # paired cohort: cropping, object creation, annotation, QC
  figures/           # one script or folder per figure
data/                # not tracked by git: download the data into the matching folders
  raw_data/                    # FASTQs, H&E/CytAssist images, Loupe alignments
  spaceranger/                 # Space Ranger outs/ per sample
  histopathology_annotation/   # QuPath GeoJSON + spot-level CSVs
  analysis/                    # intermediate results (detachment annotations and calls, TLS scores, cropped images)
  r_objects/                   # Seurat/semla .rds objects
environment/         # conda env (Python) and renv (R)
resources/           # sample list, Figure 2 config, TLS model coefficients
results/             # figure outputs, created by the scripts
```

Each data folder is split into the four cohorts:

| Cohort | Description | Sample IDs | Figures |
|---|---|---|---|
| `paired` | Paired STAY vs standard sections of 4 patients (4 in 6.5 x 6.5 mm, 4 in 11 x 11 mm capture areas) | `Patient_<n>_STAY`, `Patient_<n>_standard` | 3, 6, 7 |
| `lymph_node` | Lymph node sections of 4 patients (Patient_1' ... Patient_4') | Visium slide ID, e.g. `V53M13-062_A1` | 8 |
| `STAY` | STAY sections of the detachment analysis | `P01` ... `P32` (`P29_1`, `P29_2`) | 2 |
| `standard` | Standard-protocol sections of the detachment analysis | `S01` ... `S20` | 2 |

Data goes in `data/<type>/<cohort>/<sample_id>/`. Each cohort folder has a `README.md` with its layout and download source. `resources/sample_list.csv` lists every sample with its cohort, patient ID and (STAY) subtype. The scripts read their samples from it.

## Data availability

- **Processed data** (Space Ranger output, annotations, analysis results, Seurat objects): https://doi.org/10.5281/zenodo.23558412
- **Raw data** (`data/raw_data/`: FASTQs, images, Loupe alignments): <RAW_DATA_ACCESSION>
- **STAY cohort and lymph node:** https://doi.org/10.6019/S-BIAD3080 and https://doi.org/10.5281/zenodo.18917100

The final R objects are provided, so the figure scripts can run without redoing the preprocessing:

- `data/r_objects/paired/paired_object.rds`: pathology annotations, normalized data, NMF and deconvolution.
- `data/r_objects/lymph_node/lymph_node_object.rds`: QC-filtered lymph node object with Harmony and NMF.

## Setup

```bash
conda env create -f environment/stay-python.yaml         # all Python scripts
Rscript -e 'renv::restore(project = "environment")'      # R packages
```

In R, load the environment with `renv::load("environment")` before running a notebook. All paths are relative to the repository root. Run the Python scripts and `02_make_semla_object.R` from the root, and knit the notebooks from their own folder (the RStudio default).

## Running the analysis

**Preprocessing (paired)**, in order, in `code/preprocessing/`:

1. `01_calculate_crop_coords.py`: crops H&E images to the capture area and shifts the spot coordinates. Its output is provided in `data/analysis/paired/`.
2. `02_make_semla_object.R`: builds the semla object from the cropped images, with sections in `sample_list.csv` order.
3. `qupath_to_loupe.py`: converts QuPath annotations to spot-level CSVs (`--cohort`, default `paired`). Its output is provided in `data/histopathology_annotation/`.
4. `03_loading_reviewed_path_annotation copy.Rmd`: adds the pathology annotations (Figure 3 C/F, Figure 6 J/K, Supplementary Data 1).
5. `04_QC_normalization_scaling.Rmd`: QC, normalization and scaling (Figure 6F). Run it on `paired_object.rds` to create `vis_mod_norm.rds`, which the Figure 6 notebook needs.

**Figure 2 (STAY vs standard)**: detachment is annotated manually on the CytAssist images, blinded to sample and cohort; paths are in `resources/detachment.yaml`. Methods: [`code/figures/figure_2/METHODS.md`](code/figures/figure_2/METHODS.md).

```bash
conda activate stay-python
panel serve code/figures/figure_2/annotate_detachment.py --port 5006   # laptop: ssh -N -L 5006:localhost:5006 <server>, open localhost:5006/annotate_detachment
python code/figures/figure_2/run_detachment_pipeline.py   # per-spot detachment calls and detached area
python code/figures/figure_2/plot_detachment_cohort.py    # cohort plots and statistics
python code/figures/figure_2/plot_detachment_spatial.py   # per-sample spatial panels
```

**H&E image quality (paired STAY vs standard)**: basic metrics (contrast, entropy, sharpness, GLCM texture, colour) over the whole raw H&E image of each paired section, with every image rescaled to the coarsest pixel size (0.443 µm/px).

```bash
conda activate stay-python
python code/figures/he_quality/he_metadata.py       # TIFF metadata of the H&E and CytAssist images (fast)
python code/figures/he_quality/he_quality.py        # metrics per image (slow, needs the raw images)
python code/figures/he_quality/plot_he_quality.py   # comparison and figure from the metrics CSV
python code/figures/he_quality/he_crops.py           # thumbnails and crops (slow, needs the raw images)
python code/figures/he_quality/plot_he_overview.py  # one figure with all sections and crops
```

**TLS score (paired STAY vs standard)**: TLS model of Andersson et al. (2021), coefficients in `resources/gene_lists/`; one map per paired section (spots with TLS score > 0.01 on the cropped H&E, `sc.pl.spatial`).

```bash
conda activate stay-python
python code/figures/tls_paired/tls_paired.py   # scores per spot and the figure
```

**Diffusion (STAY vs standard)**: UMIs and genes in spots outside the tissue (raw matrix), by distance from the nearest tissue spot (Space Ranger tissue spots plus annotated detached spots; needs the Figure 2 detachment calls).

```bash
conda activate stay-python
python code/figures/diffusion/plot_diffusion.py
```

**Diffusion, Visium HD (external STAY sections)**: the same analysis on the 8 µm bins of two external Visium HD sections treated with the STAY protocol (`data/external/SIMPlex/HD/`, see its README).

```bash
conda activate stay-python
python code/figures/diffusion/plot_diffusion_hd.py
```

**Other figures**, in `code/figures/`:

| Script | Figure |
|---|---|
| `figure_6_on_reviewed_annotations_copy.Rmd` | 6 A-H, 6C, 3 G |
| `scatter_plots_figure_6E.Rmd` | 6E; housekeeping genes and common area of consecutive Patient 4 sections |
| `figure_7/figure_7_copy.Rmd` | 7 A, B, D-I; Supplementary Figures 4-11 (NMF); DEGs and pathway enrichment (Additional files 3-10) |
| `figure_7/cell_type_markers.Rmd` | Supplementary Figure 14 |
| `figure_7/semla_deconvolution.rmd` | deconvolution used in Figure 7 |
| `figure_7/cell_proportion_barplot_figure_7K.Rmd` | 7K |
| `lymph_node_analysis.qmd` | 8 |

`semla_deconvolution.rmd` also needs an external single-cell reference (`data/r_objects/paired/miniatlas.rds`), which is not included. Its results are already in `paired_object.rds`. `lymph_node_analysis.qmd` rebuilds `lymph_node_object.rds` from the Space Ranger output.

Outputs go to `results/<figure>/`, and to `results/preprocessing/` for the preprocessing plots.

## Confidentiality

This repository is shared for peer review. Please do not use or redistribute the STAY protocol or code before publication.

## Contact

First author: Leire Alonso Galicia [leire.alonso@scilifelab.se](mailto:leire.alonso@scilifelab.se)
