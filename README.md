# SimpleMicrobiome

<p align="center">
  <img src="www/261222_SimpleMicrobiome_icon_180.png" alt="SimpleMicrobiome icon" width="180" />
</p>

[![R](https://img.shields.io/badge/R-4.5.1-276DC3)](https://www.r-project.org/)
[![Shiny](https://img.shields.io/badge/Shiny-App-1F77B4)](https://shiny.posit.co/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

SimpleMicrobiome is an R Shiny application for downstream microbiome analysis with a GUI.  
It integrates data loading, preprocessing, taxa profiling, diversity, differential abundance, network analysis, and association analysis in a single workflow.
Public app: https://simplemicrobiome.mglab.org/

Current version **v1.4.3**. See the [release notes](docs/releases/2026-12-27-v1.4.3.md), [changelog](CHANGELOG.md), [user manual](docs/manual/README.md), and [versioning policy](CONTRIBUTING.md#versioning-policy).

## About the App

SimpleMicrobiome is developed and maintained by the Microbial Genomics Laboratory at Kangwon National University, Korea.

## Optional shotgun preview

Run `source("run_shotgun.R")` in R from the project root. In **Data Loading**,
choose **Shotgun Metagenomics** and **Load Example**. Select samples in
**Preprocessing**, then explore **Taxa Profiles**, **Diversity**, **Association**, **Random Forest**,
**Differential Abundance** (MaAsLin3 for taxa or functions) or **Functional Profiles**.
Regular startup keeps the 16S interface.

See the [upload guide and sample files](docs/shotgun-preview.md) and
[preview verification notes](docs/releases/shotgun-preview.md).

## Cite SimpleMicrobiome

If you use SimpleMicrobiome in your research, please cite the following article.

Na, S.-I., Kim, J., Kim, S.-Y., Park, J., & Cho, Y.-J. (2026). SimpleMicrobiome: An integrated web-based platform for streamlined microbiome data analysis and visualization. *Journal of Microbiology, 64*(9), e2606011. [DOI 10.71150/jm.2606011](https://doi.org/10.71150/jm.2606011)

## Current App Modules

- **Top**
  - App overview, quick workflow, manual, and version history
- **Data Loading**
  - Upload ASV/OTU table, taxonomy table, metadata
  - Select, load, and download bundled example datasets
  - Link to the QZA converter
- **Preprocessing**
  - Filter by read count, select samples for downstream analysis, and set shared sample and group ordering.
  - Optionally cap reads per sample. The cap is off by default and starts at 100,000 reads when enabled.
- **Taxa Profiles**
  - **Taxa Bar Plot** shows interactive sample and group-mean composition profiles with overall or group-specific Top N selection, abundance thresholds, and an `Others` category. Samples above 2,000 reads are subsampled to that depth in this module.
  - **Taxa Bubble Plot** compares mean relative abundance and prevalence across groups using bubble size and color.
  - **[Taxonomic Tree](docs/manual/taxonomic-tree.md)** displays abundance and prevalence by lineage and highlights branches leading to significant taxa.
  - **Taxa Comparison** shows group-wise abundance distributions and supports regression trend lines, paired comparisons, q-value filtering, and plot-only outlier exclusion.
- **Diversity**
  - **Alpha Diversity** compares richness and diversity indices, with within-subject pairing available.
  - **Beta Diversity** provides PCoA, NMDS, sample-wise dissimilarity plots, clustering, and EnvFit. Results include PERMANOVA and PERMDISP with optional pairwise comparisons.
  - **Constrained Ordination** uses dbRDA or CCA to model community composition with primary, additional, and conditioning variables. Plots can show taxa scores, explanatory vectors, and marginal densities.
- **Differential Abundance**
  - **ANCOM-BC2** tests differential abundance and provides forest plots, contrast heatmaps, and sample-level plots linked to the results.
  - **MaAsLin2** tests multivariable associations with categorical or continuous predictors and provides forest plots, association heatmaps, and sample-level plots.
  - **MaAsLin3** models abundance among detected samples and prevalence of detection. It provides summary and volcano plots, a filterable results table, and row-linked plots for both models.
  - **Random Forest** supports classification and regression with validation, feature importance, and SHAP visualizations.
- **Network**
  - **SparCC** estimates correlations between taxa from compositional abundance data.
  - **SPIEC-EASI** infers sparse networks of conditional associations between taxa.
  - Both modules support two-group network comparisons and export network plots, edge tables, and hub tables.
- **Association**
  - **Association Heatmap** compares taxa with selected metadata variables using effect colors and FDR markers. Group and sample views support axis swapping, and results can be exported as PNG or TSV.
  - **Taxa Correlogram** displays pairwise correlations among selected taxa.
  - **Core & Indicator Taxa** shows taxa shared across groups and tests indicator taxa for individual groups or group combinations. Plot selections link to the results table, with PNG and TSV exports.
- **Citation**
  - SimpleMicrobiome publication and method/package references

## v1.4.3 Highlights

- The new **MaAsLin2** forest plot and the updated **ANCOM-BC2** forest plot show approximate 95% confidence intervals. Both are available as PNG files.
- The app now loads several analysis packages on first use to reduce startup time.

## How to Use

SimpleMicrobiome supports three usage modes:

- Use the hosted web app (no local installation required)
- Run locally with the Docker image (recommended for local use)
- Install from source code (mainly for development or code modification)

### Use on Web

- Open: https://simplemicrobiome.mglab.org/
- Upload your input files in **Data Loading**
- Continue analysis through each module

### Run Locally with Docker (Recommended)

For local use, the Docker image is recommended because it avoids most R package
dependency conflicts that can occur when installing the latest CRAN,
Bioconductor, and GitHub packages directly on a local machine.

Docker image: https://hub.docker.com/r/mglab2252/simplemicrobiome

#### Prerequisites

- Docker Desktop for Windows or macOS, or Docker Engine for Linux
- Docker must be installed and running before executing the commands below.

The current Docker image targets the `linux/amd64` architecture. On Apple
Silicon Macs, Docker Desktop may run the image through amd64 emulation, which
can result in slower startup and execution.

#### 1) Pull the image

The commands below use the published `v1.0` image. To run the current source version, follow [Build the image from GitHub](#build-the-image-from-github).

```bash
docker pull mglab2252/simplemicrobiome:v1.0
```

#### 2) Run the app

```bash
docker run --rm -p 3838:3838 mglab2252/simplemicrobiome:v1.0
```

#### 3) Open the app

Open your browser at:

```text
http://localhost:3838
```

If port 3838 is already in use, map another local port:

```bash
docker run --rm -p 3839:3838 mglab2252/simplemicrobiome:v1.0
```

Then open:

```text
http://localhost:3839
```

#### Build the image from GitHub

To build the same application image directly from the source repository:

```bash
git clone https://github.com/yjcho2252/SimpleMicrobiome.git
cd SimpleMicrobiome
docker build --pull -t simplemicrobiome:local .
docker run --rm -p 3838:3838 --name simplemicrobiome simplemicrobiome:local
```

Then open `http://localhost:3838`. The first build can take a long time because
the required CRAN, Bioconductor, and GitHub packages are compiled and installed.
Later builds reuse Docker layers while `install.R`, `renv.lock`, and the
dependency-install section of the Dockerfile are unchanged.

### Install from Source Code

#### Prerequisites

- R 4.5.1
- Internet access for package installation
- System build tools may be required for some packages:
  - Windows: Rtools
  - macOS: Xcode Command Line Tools
  - Linux: compiler/system libraries
- The standard `source("install.R")` workflow restores the pinned dependency
  set and does not require `clarabel` or a Rust toolchain. Rust (`rustc` and
  `cargo`) may be required only when packages are installed or updated outside
  the pinned `renv.lock` and a Rust-based package such as `clarabel` must be
  compiled from source.

#### 1) Clone the repository

```bash
git clone https://github.com/yjcho2252/SimpleMicrobiome.git
cd SimpleMicrobiome
```

#### 2) Install dependencies

Run the installer script from the project root. The script restores the tested
package versions and GitHub commits recorded in `renv.lock`:

```r
source("install.R")
```

The installer restores and verifies `decontam` and the pinned GitHub revision
of `microDecon` for optional contaminant screening in **Preprocessing**.
The MicrobIEM ratio calculation uses the app's existing R environment.

#### 3) Run the app

```r
shiny::runApp("app.R")
```

If startup fails, rerun `source("install.R")` and check package/system dependency errors in the console.

## Input Data

Upload all three inputs in **Data Loading**. Include a header row in each table.

| Input | Accepted files | Expected layout |
|---|---|---|
| ASV/OTU count table | `.tsv`, `.csv`, `.txt`, QIIME 2 feature table `.qza` | One feature per row, feature IDs in the first column, and numeric read counts in the sample columns. Use sample IDs as column headers. |
| Taxonomy table | `.tsv`, `.csv`, `.txt`, QIIME 2 taxonomy `.qza` | One feature per row, feature IDs in the first column, and taxonomic ranks such as `Phylum` and `Genus` in the remaining columns. |
| Sample metadata | `.tsv`, `.csv`, `.txt`, `.xlsx`, `.xls` | One sample per row. The first column is read as `SampleID`. Other columns can hold groups, covariates, or subject IDs. |

- Use unique IDs that match exactly across files. Feature IDs must match between the count and taxonomy tables, and sample IDs must match between the count table headers and metadata. The loader removes zero-sum features and samples.
- Text files can be tab- or comma-delimited. For Excel metadata, the app reads the first worksheet. Store sample IDs with leading zeros as text in Excel. If metadata contains only the sample ID column, the app adds a default `Group` column with value `All`.
- You can mix QIIME 2 artifacts with text tables. The app sends uploaded `.qza` files to the configured converter service and reads the returned TSV tables. You can also upload TSV outputs from the standalone QZA Converter.
- Use **Load Example** to try the HMP V3–V5 body-site or SprockettTH multi-age fecal dataset. Use **Download Example** to get an app-ready ZIP of the selected dataset.

See the [Data Loading guide](docs/manual/data-loading.md) for example datasets and validation details.

## Recommended Workflow

1. Load data in **Data Loading**.
2. Apply filters in **Preprocessing**.
3. Run analysis modules in each menu (Taxa Profiles, Diversity, Differential Abundance, Network, Association).
4. Check **Citation** for method references.

### Analysis Queue

The queue starts jobs in submission order and runs up to four at a time by
default. The heading shows your most recent active job. Expand **Analysis queue**
to see details for all your active jobs.

For self-hosted deployments, `SIMPLEMICROBIOME_QUEUE_WORKERS` sets the worker
limit and `SIMPLEMICROBIOME_QUEUE_DIR` sets the queue's writable local storage.

### Periodic Garbage Collection

Set `SIMPLEMICROBIOME_GC_INTERVAL_SECONDS=300` to run full R garbage collection
about every five minutes. The default of `0` disables the timer.

## Troubleshooting

- Verify delimiter consistency and header rows.
- Verify sample ID matching between abundance and metadata.
- Verify taxa ID matching between abundance and taxonomy.
- If a module output is empty, revisit preprocessing filters and group sizes.
- For Docker mode, check that Docker Desktop or Docker Engine is running and that the selected local port is not already in use.
- If an analysis reports a missing queue package such as `filelock`, rebuild the
  Docker image from the checkout containing the current `renv.lock` and recreate
  the container from that image with its existing deployment settings.
- For source-code installation, ensure `source("install.R")` completes without missing-package errors.

## License

This project is licensed under the MIT License.  
See [LICENSE](LICENSE) for details.
