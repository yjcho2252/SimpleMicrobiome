# Changelog

## [Unreleased]

- Add an opt-in shotgun workspace for MetaPhlAn 4, HUMAnN 3 and Meteor2 with shared sample selection, profile plots, taxonomic diversity and stratified pathway contributions.
- Test shotgun taxonomic profiles with MaAsLin3 at any reported rank, using the denominator selected in Preprocessing.
- Test HUMAnN pathways and Meteor2 functions with a separate Functional MaAsLin3 view in the same menu.
- Open Core & Indicator Taxa, Constrained Ordination, Taxonomic Tree, Association Heatmap, Taxa Correlogram and Random Forest to shotgun taxonomic profiles.
- Add a CLR for proportions to the shotgun views, including Taxa Comparison and Aitchison distance in Beta Diversity.
- Add functional association heatmaps, including a function by sample view, functional correlograms and function-taxa correlations.
- Group functions into higher levels with an optional hierarchy file.
- Check sample IDs before parsing HUMAnN and Meteor2 values, limit preview copies and process contribution percentages in blocks.
- Run only the selected analysis type on each page. Switching between amplicon and shotgun reloads the app after a confirmation.
- Turn off JIT compilation in the app process to shorten the first session start.
- Show the last completed analysis in the queue panel, including jobs too short to appear as running.
- Include example tables, a [shotgun guide](docs/shotgun-preview.md) and [verification steps](docs/releases/shotgun-preview.md).

All notable changes to this project are documented in this file.

## [2026-12-27] v1.4.3

- Added MaAsLin2 forest plots with PNG export. Forest plots in MaAsLin2 and ANCOM-BC2 now show approximate 95% confidence intervals.
- Reduced startup work by loading selected analysis packages on demand. See the [release notes](docs/releases/2026-12-27-v1.4.3.md).

## [2026-12-23] v1.4.2

- Clarified paired test names and overall p-values in Alpha Diversity and Taxa Comparison.
- Added software version reporting and session downloads to Citation. Refined plot colors and tree label spacing. See the [release notes](docs/releases/2026-12-23-v1.4.2.md).

## [2026-12-16] v1.4.1

- Added within-group and between-group dissimilarity plots showing mean distances per sample.
- Added metadata column reordering and sample label selection in Preprocessing. Improved plot sizing and loading feedback.
- Clarified unavailable tests, added ANCOM-BC2 significance controls and changed the MaAsLin2 display threshold to 0.1. See the [release notes](docs/releases/2026-12-16-v1.4.1.md).

## [2026-12-13] v1.4.0

- Added **Taxonomic Tree** to compare abundance across groups and highlight significant taxa using Wilcoxon, ANCOM-BC2, MaAsLin2 or MaAsLin3 results.
- Added sample metadata editing in Preprocessing and expanded differential abundance filters and model settings. See the [release notes](docs/releases/2026-12-13-v1.4.0.md).

## [2026-12-12] v1.3.8

- Reuse or export Beta Diversity cluster assignments as sample metadata, and review Global BEST permutation results.
- Refined plot controls, analysis settings, and status messages across modules.
- Added feature names and reference numbers to the Citation tab. See the [release notes](docs/releases/2026-12-12-v1.3.8.md).

## [2026-12-11] v1.3.7

- Cluster samples within primary groups in Taxa Bar Plot and display group metadata as facets or color strips.
- See clearer status messages during app startup and while plots refresh after data changes.
- Plot widths are more consistent across modules, and UpSet plots have improved spacing. See the [release notes](docs/releases/2026-12-11-v1.3.7.md).

## [2026-12-10] v1.3.6

- Added optional contaminant screening with decontam, the MicrobIEM ratio filter, and microDecon, with preview, apply, and undo.
- Added interactive sample read-count plots and sample-level removal details in Preprocessing.
- Added a mock community example with negative controls and standardized the module guides. See the [release notes](docs/releases/2026-12-10-v1.3.6.md).

## [2026-12-09] v1.3.5

- Added browser-based saving and restoring of loaded data.
- Improved plot sizing, display controls, and heatmap readability.
- Added taxonomic rank selection to Alpha Diversity and full-matrix downloads to Taxa Bar Plot and Taxa Comparison. See the [release notes](docs/releases/2026-12-09-v1.3.5.md).

## [2026-12-08] v1.3.4

- Standardized plot legends and result panels across analysis modules.
- Added scientific notation for p-value labels in Alpha Diversity and Taxa Comparison.
- Clarified Taxa Comparison filtering and significance in Association Heatmap previews. See the [release notes](docs/releases/2026-12-08-v1.3.4.md).

## [2026-12-06] v1.3.3

- Taxa Comparison filters statistical tests by detection prevalence and shows an overall detection summary.
- Association Heatmap previews reuse the heatmap's samples and transformed values, with pairwise brackets in the preview and significance marks enabled by default in Group Summary.
- Plot label angles stay fixed during resizing, and loading indicators are more consistent across analysis views. See the [release notes](docs/releases/2026-12-06-v1.3.3.md).

## [2026-12-06] v1.3.2

- Added a Taxa Comparison preview when clicking a taxon cell in Association Heatmap's group and sample views.
- Refined plot loading messages and spinners, including in Alpha and Beta Diversity, and improved reuse of unchanged analysis results.
- Added automatic X-axis label angles to supported plots and refined plot sizing and labels. See the [release notes](docs/releases/2026-12-06-v1.3.2.md).

## [2026-12-05] v1.3.1

- Made the Analysis Queue visible across tabs and added plain-language status for your latest active job.
- Improved plot loading and reduced repeated statistical calculations in Taxa Comparison.
- Added optional periodic garbage collection for self-hosted deployments. See the [release notes](docs/releases/2026-12-05-v1.3.1.md).

## [2026-12-01] v1.3.0

- Added a shared background queue for all analysis menus, with live job status, queue positions, and wait estimates. Up to four jobs can run at once by default.
- Added BIOENV with a Global BEST permutation test in Beta Diversity and refined heatmap displays and result downloads. See the [release notes](docs/releases/2026-12-01-v1.3.0.md).

## [2026-11-29] v1.2.4

- Association Heatmap supports selecting multiple metadata variables, coloring cells by effect direction and size, and swapping axes in every view.
- Added optional pairwise PERMDISP in Beta Diversity and marginal density displays in Beta Diversity and Constrained Ordination.
- Added summary heatmaps to ANCOM-BC2 and MaAsLin2 and aligned differential-abundance grouping controls. See the [release notes](docs/releases/2026-11-29-v1.2.4.md).

## [2026-11-29] v1.2.3

- Added optional Pairwise PERMANOVA with Holm-adjusted p-values.
- Reduced repeated calculations and plot data preparation in Taxa Bar Plot, Taxa Comparison, and Association Heatmap.
- Updated plot controls, IndVal references, and input documentation. MaAsLin3 runs with one core. See the [release notes](docs/releases/2026-11-29-v1.2.3.md).

## [2026-11-28] v1.2.2

- Added an optional, adjustable per-sample read cap and group mean relative abundance in Core Taxa results.
- Refined Alpha Diversity, Association Heatmap, and Core & Indicator Taxa controls, result displays, and module guides. See the [release notes](docs/releases/2026-11-28-v1.2.2.md).

## [2026-11-27] v1.2.1

- Moved Alpha and Beta Diversity downloads to the settings panel, added a Beta Diversity analysis selector, and refined result-card visibility.
- Aligned download buttons and plot labels across modules, simplified UpSet controls, and reused automatic analysis results when inputs are unchanged.
- Updated module guidance and added Bubble Plot, Correlogram, and UpSet links to the in-app manual index. See the [release notes](docs/releases/2026-11-27-v1.2.1.md).

## [2026-11-26] v1.2.0

- Added Taxa Bubble Plot, Taxa Correlogram, and Upset Plot.
- Expanded Association Heatmap views and standardized plot settings, palettes, and result panels.
- Added independent scrolling for settings and results on larger screens and aligned waiting messages and grouping controls.
- Added direct QZA feature and taxonomy uploads through the configured converter and support for Excel metadata. See the [release notes](docs/releases/2026-11-26-v1.2.0.md).

## [2026-11-26] v1.1.6

- Added primary-group panels for categorical subgroups in Association Heatmap.
- Added within-subject sample connections to PCoA, NMDS, and Constrained Ordination.
- Added Auto and Manual plot sizing to Taxa Barplot and Association Heatmap.
- Refined figure legends, MaAsLin3 result views, and tabular data loading. See the [release notes](docs/releases/2026-11-26-v1.1.6.md).

## [2026-11-24] v1.1.5

- Improved taxa and explanatory-variable overlays in Beta Diversity and Constrained Ordination, including clearer labels and optional group hulls.
- Corrected EnvFit taxa result mapping so effect sizes and permutation p-values are reported and displayed consistently.
- Aligned differential-abundance terminology and added subgroup analysis to MaAsLin3 with clearer status and waiting states.
- Standardized display-section and module naming across the interface. See the [release notes](docs/releases/2026-11-24-v1.1.5.md).

## [2026-11-23] v1.1.4

- Separated Beta Diversity and Constrained Ordination under the Diversity menu and renamed Correlation Heatmap to Association Heatmap.
- Expanded Constrained Ordination with multivariable and conditioning models, environmental and taxa display controls, and the same dbRDA distance options used by Beta Diversity.
- Reorganized Beta Diversity into core and optional post-ordination analyses, with clearer variable selection and improved biplot stability.
- Standardized PNG exports at 300 dpi across analysis modules. See the [release notes](docs/releases/2026-11-23-v1.1.4.md).

## [2026-11-23] v1.1.3

- Added shared sample and group plot ordering in Preprocessing and applied it across supported plots.
- Improved Correlation Heatmap color scaling, palette choices, cell separation, and legend placement.
- Refined plot-order behavior and related user guidance. See the [release notes](docs/releases/2026-11-23-v1.1.3.md).

## [2026-11-22] v1.1.2

- Beta Diversity adds PERMDISP, covariate-adjusted PERMANOVA with comparisons on the same samples, and sample color overlays.
- Rarefaction is handled by individual modules. Jaccard uses the lowest selected read depth, and Taxa Bar Plot caps each sample at 2,000 reads.
- Taxa Comparison adds plot-only outlier exclusion. Diversity and association plots improve point outlines, labels, and significance annotations.
- MaAsLin3 improves the Results Table and Association Detail layout and corrects coefficient interval labels. See the [release notes](docs/releases/2026-11-22-v1.1.2.md).

## [2026-11-22] v1.1.1

- Preprocessing now uses the lowest selected read count as its optional rarefaction depth.
- Taxa Barplot adds interactive tooltips, legend highlighting, screen-fit sizing, and group-based taxon selection. It reuses plot and export calculations.
- Alpha Diversity and Taxa Comparison default to violin plots and offer dot sizing and X-axis label rotation. Added palettes across taxa and diversity plots.
- ANCOM-BC2 adds row-linked abundance plots, a forest plot, and a contrast heatmap. MaAsLin3 adds a volcano plot and a status panel.
- SparCC keeps group panels visible when no edges meet the display cutoff. Differential abundance and network result tables display numeric values to two decimal places.
- Added the publication citation to the project README and updated the manuals. See the [release notes](docs/releases/2026-11-22.md).

## [2026-11-21] v1.1

### Added

- Added MaAsLin3 to Differential Abundance, with abundance and prevalence models, an official summary plot with PNG and PDF exports, a filterable results table, and sample-level association plots.
- Added continuous primary predictors and numeric-to-categorical selection to MaAsLin2. Added an association heatmap and sample-level plots linked to result rows.

### Changed

- MaAsLin2 and MaAsLin3 warn when a categorical comparison variable has more than 10 observed levels and allow users to choose the groups to analyze.
- Linked association detail plot dimensions and fonts to each module's plot controls, and placed the MaAsLin2 status panel below the heatmap.
- Standardized dropdown text and placeholders at 12 px across modules.

### Documentation

- Added the MaAsLin3 manual and method reference, and updated the MaAsLin2 manual. See the [release notes](docs/releases/2026-11-21.md).

## [2026-11-20] v1.0

### Added

- Added a SimpleMicrobiome publication citation and journal link to the first screen and the Citation tab.
- Added optional read subsampling without replacement in Preprocessing, with a default depth of 10,000 reads per sample when enabled.

### Documentation

- Updated the manual and added [release notes](docs/releases/2026-11-20.md).

## [2026-07-31]

### Changed

- Added a persistent BuildKit cache for the R 4.5.1 `renv` package environment during Docker builds.
- Added up to five automatic dependency-restoration attempts with incremental delays for transient repository or download failures.
- Enabled non-interactive `renv` consent in `install.R` for unattended Docker and scripted installations.

### Notes

- These changes improve installation reliability and do not alter analytical calculations.
- Detailed release notes: `docs/releases/2026-07-31.md`

## [2026-07-28]

### Added

- Added a root-level Docker build for R 4.5.1 and a tested `renv.lock` dependency set.

### Changed

- Made taxonomic-level selectors dataset-aware across Taxa Bar Plot, ANCOM-BC2, MaAsLin2, Random Forest, SparCC, SPIEC-EASI, Correlation Heatmap, and Association Biplot.
- Made run-triggered result tabs detect changed data or analysis settings and request a rerun instead of combining stale results with updated labels or legends.
- Improved SparCC and SPIEC-EASI hub scoring, modularity reporting, and valid zero-edge network handling.
- Added Association Biplot transformation and permutation details to the GUI, figure legend, and manual.
- Updated `install.R` and README installation guidance for the pinned R 4.5.1 environment.
- Removed the SprockettTH subset's all-`Unclassified` `Strain` column.

### Notes

- Detailed release notes: `docs/releases/2026-07-28.md`

## [2026-07-08]

### Changed
- Beta diversity (`modules/mod_beta.R`):
  - Renamed the NMDS action button from `Redraw Plot` to `Re-run NMDS`.
  - Set NMDS ordination to use 2 dimensions and `trymax = 20`.
  - Added NMDS run details to the results panel, including tool, taxonomic level, distance metric, dimensions, final stress, starts, trymax, and convergence status.
  - Added NMDS run details to the plot description when the NMDS tab is active.
- Documentation (`README.md`):
  - Reframed the app as a downstream microbiome analysis GUI.
  - Documented three usage modes: hosted web app, Docker image, and source-code installation.
  - Added recommended Docker pull/run instructions and Docker-specific troubleshooting guidance.

### Notes
- Detailed release notes: `docs/releases/2026-07-08.md`

## [2026-06-30]

### Fixed
- ANCOM-BC2 (`modules/mod_ancom.R`):
  - Kept the ranked bar plot axis anchored at zero so bars remain visible when all selected LFC values are positive.
  - Filtered bar-plot input to finite LFC values before ranking and axis calculation.
- SparCC (`modules/mod_sparcc.R`):
  - Prevented `Compare two groups` selection from triggering NetCoMi/SparCC estimation before `Run SparCC` is clicked.
  - Added DataTables panel spacing for the `Table`, `Differential Edges`, and `Hub Table` tabs to prevent overlap with the legend/status area.
  - Added TSV download buttons for `Differential Edges` and `Hub Table`.
  - Fixed `Comparison Network` PNG downloads by explicitly rendering the ggplot object before closing the graphics device.
- SpiecEasi (`modules/mod_SpiecEasi.R`):
  - Added TSV download buttons for `Differential Edges` and `Hub Table`.
- App shell (`app.R`):
  - Switched the browser tab favicon to the PNG icon asset so browsers render it reliably.
  - Aligned `www/favicon.svg` with the 260617 PNG icon asset for consistency.

### Changed
- Manual documentation:
  - Updated ANCOM-BC2, MaAsLin2, SparCC, SpiecEasi, Correlation Heatmap, Taxa Profiles, and Random Forest manuals to match current UI controls and server behavior.
  - Expanded the Data Loading manual with bundled example dataset descriptions, recommended metadata variables, and references for the HMP V3-V5 and SprockettTH examples.
  - Documented MaAsLin2 automatic normalization/transform settings by analysis method (`LM = TSS + LOG`, `ZINB = NONE + NONE`).
  - Clarified ANCOM-BC2 log2FC direction, `diff = TRUE`/q-value behavior, and bar-plot top-10/fallback logic.
  - Removed unsupported SparCC p-value threshold wording and documented minimum edge-weight filtering plus descriptive two-group network comparison behavior.

### Notes
- Detailed release notes: `docs/releases/2026-06-30.md`

## [2026-06-29]

### Changed
- Installation (`install.R`):
  - Reduced dependency installation to runtime package categories (`Depends`, `Imports`, and `LinkingTo`) to avoid installing unnecessary optional packages.
  - Added `CVXR` to the regular CRAN dependency list and removed the older CVXR pinning workflow so ANCOMBC can use the current R 4.5/Bioconductor-compatible CVXR requirement.
  - Pinned `RcppArmadillo` to `15.0.2-2` to match the tested Docker environment and avoid C++ standard mismatches during GitHub package compilation on Windows.
  - Pinned `SPRING` to commit `3d641a4b939b1b3cc042c064a05000aa48266af0` for compatibility with the current R 4.5 local deployment workflow.
  - Pinned `rbiom` to `2.2.1` so NetCoMi 1.2.0 can load against the expected `unifrac()` API.
  - Added source installation handling for `bluster`, which may not be available as a Windows binary in the required Bioconductor setup.
  - Improved package detection and GitHub package-name parsing so pinned GitHub specs are checked by package name rather than full repository spec.
- Data Loading (`modules/mod_fileload.R`):
  - Added an `Example dataset` selector for bundled example datasets.
  - Updated `Load Example` and `Download Example` so both actions use the currently selected dataset.
  - Added support for the HMP V3-V5 body-site cohort and SprockettTH multi-age fecal cohort examples.
- Random Forest (`modules/mod_randomforest.R`):
  - Improved report text so the displayed outcome variable uses the resolved grouping/outcome label, including the primary grouping fallback.
- Documentation:
  - Updated the README local requirement to R 4.5.0.
  - Updated the Data Loading manual to describe the multiple example dataset workflow.

### Notes
- Detailed release notes: `docs/releases/2026-06-29.md`

## [2026-06-19]

### Changed
- Installation (`install.R`):
  - Pinned `CVXR` to `1.0-13` so `ANCOMBC` can load with the expected `solve()` API.
  - Reinstalled `ANCOMBC` after pinning `CVXR` to recover environments that already had a mismatched namespace.
  - Added `circlize` to the CRAN install list and aligned the dependency list with the codebase.
- ANCOM-BC2 (`modules/mod_ancom.R`):
  - Moved prevalence filtering to run after fixed and random effect terms are prepared.
  - Updated on-screen status text to describe the new filtering order.
- MaAsLin2 (`modules/mod_maaslin2.R`):
  - Moved prevalence filtering to run after fixed and random effect terms are prepared.
  - Updated on-screen status text to describe the new filtering order.
- Beta diversity (`modules/mod_beta.R`):
  - Reordered the sidebar so `Within-Subject Pairing` now appears under ordination setup controls.
- Branding assets:
  - Replaced the favicon with the new SimpleMicrobiome icon asset.
  - Updated the wordmark/README branding to use the new icon asset.

## [2026-06-15]

### Changed
- Alpha Diversity (`modules/mod_alpha.R`):
  - Added `Within-Subject Pairing` controls with subject-aware pairing lines.
  - Paired comparisons now use paired `t-test` / paired `Wilcoxon signed-rank test` when repeated measurements are available, and repeated-measures `Friedman test` for 3+ groups.
  - Updated on-screen status text to clarify when paired data are available and when pairing is not ready.
- Taxa Comparison (`modules/mod_taxa_comparison.R`):
  - Refined pairing-line rendering and paired-mode handling around x-axis grouping and repeated-measures checks.
  - Adjusted regression q-value label placement and pairing-related status text.
- Beta Diversity (`modules/mod_beta.R`):
  - Added `Within-Subject Pairing` controls and subject-aware PERMANOVA status text.
  - Paired PERMANOVA now uses `vegan::adonis2()` with subject blocking when repeated measurements are available.
  - Displayed the PERMANOVA tool label in the results box so the calculation source is explicit.
- File load (`modules/mod_fileload.R`):
  - Added a spinner-based waiting state that appears only while the file set is actively being parsed.
- Manual documentation:
  - Updated `docs/manual/alpha-diversity.md`, `docs/manual/beta-diversity.md`, `docs/manual/taxa-profiles.md`, and `docs/manual/data-loading.md` to match the current pairing and loading behavior.

## [2026-06-09]

### Changed
- Alpha diversity (`modules/mod_alpha.R`):
  - Added `Violin plot` and `Jitter plot` options to the plot-type selector.
  - Moved plot download buttons into the plot area and removed the duplicate top-level download buttons.
  - Updated plot legend text to state that bar-plot error bars represent standard error (SE).
  - Kept `Kruskal-Wallis` display as overall p-value text only, without pairwise brackets.
- Beta diversity (`modules/mod_beta.R`):
  - Moved PCoA/NMDS download buttons into their respective tabs.
  - Added optional centroid markers and sample-to-centroid line overlays, with group-matched colors.
  - Default centroid display is off.
- Taxa Comparison (`modules/mod_taxa_comparison.R`):
  - Reverted the secondary-group facet layout to `facet_grid` after testing nested-facet behavior.
- Taxa Bar plot (`modules/mod_barplot.R`):
  - Added abundance-threshold taxa filtering alongside top-N taxa selection.
- File load (`modules/mod_fileload.R`):
  - Improved invalid-file error handling with file-specific messages that prompt users to re-upload.
- Manual documentation:
  - Updated `docs/manual/ancom-bc2.md`, `docs/manual/maaslin2.md`, and `docs/manual/taxa-profiles.md` to match current filtering and plotting behavior.

### Notes
- Detailed release notes: `docs/releases/2026-06-09.md`

## [2026-06-08]

### Changed
- PNG export behavior:
  - Standardized several module downloads to 300 DPI while preserving user-selected plot dimensions more consistently.
  - Updated export handling in beta diversity, association biplot, heatmap, Random Forest, and SPIEC-EASI modules.
- SPIEC-EASI (`modules/mod_SpiecEasi.R`):
  - Applied the current minimum edge-weight filter to differential edge comparison outputs.
  - Improved table panel spacing for edge, differential-edge, and hub tables.
  - Added additional run/download guards and adjusted comparison table pagination.
- Beta diversity (`modules/mod_beta.R`):
  - Improved EnvFit factor-variable resolution and factor-level label cleanup.
  - Updated factor vector labels to show variable and level information more clearly.
- ANCOM-BC2 and MaAsLin2 (`modules/mod_ancom.R`, `modules/mod_maaslin2.R`):
  - Increased ranked bar-plot title emphasis relative to the selected base font size.
- Workflow overview (`www/workflow-overview.svg`):
  - Updated the Taxa Profiles icon to better represent grouped composition profiles.

### Notes
- Detailed release notes: `docs/releases/2026-06-08.md`

## [2026-05-08]

### Changed
- Taxa Comparison (`modules/mod_taxa_comparison.R`):
  - Decoupled `Show Regression Line` behavior from `Show only q-value < 0.05` taxa filtering.
  - Removed trend-specific filtering branch so significance-only filtering now consistently uses taxa-level `q < 0.05` from `taxa_stats()`.
- Manual documentation:
  - Updated `docs/manual/taxa-profiles.md` to reflect independent regression-line behavior and q-value wording (`q-value` labels, no `Auto` group-type description).

### Notes
- Detailed release notes: `docs/releases/2026-05-08.md`

## [2026-05-07]

### Changed
- Heatmap (`modules/mod_heatmap.R`):
  - Updated subgroup `Primary level to include` logic to use distinct level count.
  - Primary-level choices are now shown only when the number of distinct levels is fewer than `10`.
  - Updated status text to match the new distinct-level-count rule.
- ANCOM (`modules/mod_ancom.R`):
  - Added optional `Enable ordered trend test` toggle.
  - Enabled ANCOM-BC2 trend testing only when explicitly enabled and when 3+ levels are selected.
  - Added trend-control argument wiring and propagated trend outputs into processed results (`trend_*` columns when available).
- SpiecEasi (`modules/mod_SpiecEasi.R`):
  - Added run guard and 10-second cooldown to prevent repeated execution requests.
- Taxa Comparison (`modules/mod_taxa_comparison.R`):
  - Simplified trend group type to explicit `Categorical`/`Continuous` selection.
  - Changed significance-only filtering to use q-value thresholding (`q < 0.05`).
  - Applied multiple-testing adjustment to trend-related significance outputs and labels.
- Top page (`modules/mod_top.R`):
  - Replaced detailed historical update list with concise versioned highlights.

### Notes
- Detailed release notes: `docs/releases/2026-05-07.md`

## [2026-05-05]

### Changed
- Alpha diversity (`modules/mod_alpha.R`):
  - Rarefaction depth now uses `min(min(sample_sums), 100000)`.
  - Added explicit status text when rarefaction depth is capped at `100000`.
- Taxonomy-rank selector updates (Strain support):
  - Added `Strain` in:
    - `modules/mod_ancom.R`
    - `modules/mod_biplot.R`
    - `modules/mod_heatmap.R`
    - `modules/mod_maaslin2.R`
    - `modules/mod_randomforest.R`
    - `modules/mod_sparcc.R`
    - `modules/mod_spieceasi.R`
- Rank parsing/labeling updates for Strain-aware handling:
  - `modules/mod_ancom.R`
  - `modules/mod_maaslin2.R`
  - `modules/mod_randomforest.R`
- Bar plot (`modules/mod_barplot.R`):
  - Added `Strain` support in level selection/prefix mapping.
- Citation (`modules/mod_citation.R`):
  - Added `randomForest` R package citation entry.

### Added
- New MetaPhlAn conversion utility:
  - `scripts/generate_SM_format.py`

### Fixed
- Prevented duplicate run execution by adding running-state guard and 10-second cooldown to run-triggered modules:
  - `modules/mod_ancom.R`
  - `modules/mod_maaslin2.R`
  - `modules/mod_randomforest.R`
  - `modules/mod_sparcc.R`
  - `modules/mod_spieceasi.R`
  - `modules/mod_biplot.R`
  - `modules/mod_heatmap.R`
  - `modules/mod_beta.R` (`Run Clustering`, `Run EnvFit`)
- Synchronized `Reference level` choices to selected `Comparison groups (levels)` to prevent missing/invalid reference selection:
  - `modules/mod_ancom.R`
  - `modules/mod_maaslin2.R`
- Added metadata fallback for single-column input (`SampleID` only): auto-create `Group = "All"` with warning.
  - `modules/mod_fileload.R`
- Resolved parser initialization risk by removing UTF-8 BOM from module files.

### Notes
- Detailed release notes: `docs/releases/2026-05-05.md`

## [2026-05-03]

### Changed
- Association biplot (`modules/mod_biplot.R`):
  - Added `Analysis method` selector with `dbRDA (capscale)` and `CCA` options.
  - Added method-specific ordination flow:
    - `dbRDA`: distance-based `capscale` with PERMANOVA outputs.
    - `CCA`: `cca`-based constrained ordination without distance-metric application.
  - Updated title/axis/status and legend messaging to reflect selected method (`CAP1/2` vs `CCA1/2`).
  - Added UI behavior to disable distance metric when `CCA` is selected.
- Beta diversity (`modules/mod_beta.R`):
  - Added `Show Group Hulls` option and convex hull overlays (`chull`) for PCoA/NMDS groups.
  - Fixed hull fill mapping to use primary-group custom colors consistently.
  - Changed group ellipse level to `80%` (`level = 0.80`) for PCoA/NMDS.
  - Updated figure legend text to mention 80% ellipses and hull overlays when enabled.
- Manual documentation:
  - Updated `docs/manual/association-biplot.md` for analysis-method and distance-metric behavior.
  - Updated `docs/manual/beta-diversity.md` for hull usage and interpretation notes.

### Notes
- Detailed release notes: `docs/releases/2026-05-03.md`

## [2026-05-04]

### Added
- Added new icon asset:
  - `www/icon_bw2.png`

### Changed
- App bootstrap (`app.R`):
  - Added shared package imports (`httr2`, `readr`, `dplyr`) for centralized dependency loading.
- Module dependency cleanup:
  - Removed redundant top-level `library(...)` declarations in:
    - `modules/mod_ancom.R`
    - `modules/mod_preprocessing.R`
    - `modules/mod_taxa_comparison.R`
    - `modules/mod_convert.R`
- UI and wording:
  - `modules/mod_alpha.R`: changed default plot height from `400` to `500`.
  - `modules/mod_fileload.R`: renamed `Metadata File` label to `Metadata Table`.
  - `modules/mod_beta.R`: added clustering status text `Method: PAM (Partitioning Around Medoids)`.
  - `README.md`: updated feature wording for Taxa Comparison and Association Biplot (`dbRDA/CCA`).
  - `modules/mod_top.R`: added update history line for `260502` CCA addition.
- Code organization:
  - Added `## UI` / `## Server` section comments in `modules/mod_biplot.R`, `modules/mod_heatmap.R`, and `modules/mod_convert.R`.

### Notes
- Detailed release notes: `docs/releases/2026-05-04.md`

## [2026-05-02]

### Changed
- Taxa bar plot (`modules/mod_barplot.R`):
  - Enabled `SampleID` in primary/secondary group selector choices.
  - Preserved default preference for non-`SampleID` variables when available.
- Taxa comparison (`modules/mod_taxa_comparison.R`):
  - For within-subject pairing with 3+ groups, updated overall test to repeated-measures `Friedman test`.
  - Updated status text to report repeated-measures overall testing behavior.
- Beta diversity (`modules/mod_beta.R`):
  - Updated legend wording to append `distance` for non-Aitchison metric labels (for example, `Jensen-Shannon distance`).
- Preprocessing (`modules/mod_preprocessing.R`):
  - Updated sample-selection summary text to `Total: N samples` and `Selected: M samples`.
- Manual documentation:
  - Updated `docs/manual/taxa-profiles.md` for current `SampleID` grouping-selector behavior in Taxa Bar plot.
  - Updated `docs/manual/preprocessing.md` with current sample-count summary wording.

### Notes
- Detailed release notes: `docs/releases/2026-05-02.md`

## [2026-04-29]

### Added
- Added module guide documentation under `docs/manual/`:
  - `README.md` (guide index)
  - `data-loading.md`
  - `preprocessing.md`
  - `taxa-profiles.md`
  - `alpha-diversity.md`
  - `beta-diversity.md`
  - `ancom-bc2.md`
  - `maaslin2.md`
  - `random-forest.md`
  - `sparcc.md`
  - `spieceasi.md`
  - `correlation-heatmap.md`
  - `association-biplot.md`
  - `citation.md`
- Added browser-rendered guide pages in `docs/manual_html/`.
- Added transparent icon asset:
  - `www/icon_transparent.png`

### Changed
- Top page guide access (`modules/mod_top.R`):
  - Added Guide link on Top page.
  - Updated path to `/manual/README.html`.
- Static resource mapping (`app.R`):
  - Added `addResourcePath("docs", ...)`.
  - Added `addResourcePath("manual", ...)`.
- Manual index links (`docs/manual/README.md`):
  - Updated links to `/manual/*.html` endpoints.
- README branding (`README.md`):
  - Updated top icon to `www/icon_transparent.png`.
- Taxa comparison (`modules/mod_taxa_comparison.R`):
  - Added trend-line controls near Within-Subject Pairing (`Show trend line`, `Trend Line Method`).
  - Added `Scatter plot` mode and auto-switched to scatter when trend line is enabled.
  - Added facet-level trend p-value annotations (`p-value = ...`) during trend-line display.
  - Enabled smoothing interval display for trend lines (`se = TRUE`) and adjusted p-value text placement/margins to reduce overlap.
  - Included `SampleID` in Primary Group choices while defaulting to a non-`SampleID` variable when available.
- Beta diversity (`modules/mod_beta.R`):
  - Included `SampleID` in Primary Variable choices while defaulting to a non-`SampleID` variable when available.
  - Added optional cluster-color overlay on ordination dots with `Cluster` legend categories.
  - Clarified clustering result text: average silhouette width definition and optimal `k` selection rule (maximize average silhouette width).
- Association navigation (`app.R`):
  - Removed the Correlation Plot entry and server wiring after module removal (`mod_scatter`).
- Manual documentation:
  - Updated `docs/manual/taxa-profiles.md` with scatter plot and trend-line workflow options/behavior.
  - Updated `docs/manual/beta-diversity.md` with cluster color overlay guidance, `SampleID` primary-variable default behavior, and silhouette interpretation notes.

### Removed
- Removed previous icon file:
  - `www/SimpleMicrobiome_icon3.png`
- Removed module file:
  - `modules/mod_scatter.R`

### Notes
- Detailed release notes: `docs/releases/2026-04-29.md`

## [2026-04-30]

### Changed
- File upload limit:
  - Increased Shiny upload request size limit to 100MB in `app.R`.
- Beta diversity (`modules/mod_beta.R`):
  - Added `Jensen-Shannon` distance metric option (`jsd`) to the distance selector.
  - Wired Jensen-Shannon labeling into beta diversity result/report text.
- Taxa comparison (`modules/mod_taxa_comparison.R`):
  - Fixed scatter + continuous regression mode so the x-axis is rendered as continuous numeric values (not categorical labels).
  - Updated trend UI wording to regression wording:
    - `Show Trend Line` -> `Show Regression Line`
    - `Trend Line Method` -> `Regression method`
  - Removed `Linear regression (lm)` from regression method choices; available methods are now `Spearman` and `Pearson` (default `Spearman`).
  - Updated figure legend text to describe active regression mode and method when regression mode is enabled.
  - Updated taxa-list significance filtering (`Show only taxa with p-value < 0.05`) to recalculate p-values using regression settings when regression mode is enabled.
  - For within-subject pairing with 3+ groups, changed overall test from non-repeated Kruskal-Wallis handling to repeated-measures Friedman test.
- Manual documentation:
  - Updated `docs/manual/taxa-profiles.md` terminology and behavior notes to match regression wording and filtering logic.
  - Updated `docs/manual/beta-diversity.md` distance-method section with Jensen-Shannon usage guidance.

### Notes
- Detailed release notes: `docs/releases/2026-04-30.md`

## [2026-04-28]

### Added
- Added a new icon asset for documentation branding updates:
  - `www/SimpleMicrobiome_icon3.png`

### Changed
- README branding (`README.md`):
  - Placed the project icon under the title section.
  - Tuned icon display width for GitHub readability (`width="220"`).

### Notes
- Detailed release notes: `docs/releases/2026-04-28.md`

## [2026-04-27]

### Added
- Replaced the workflow overview SVG with a full end-to-end app workflow diagram:
  - `www/workflow-overview.svg`
- Added explicit subgroup toggles to simplify primary/secondary grouping flows across major analysis modules:
  - `modules/mod_ancom.R`
  - `modules/mod_maaslin2.R`
  - `modules/mod_randomforest.R`
  - `modules/mod_sparcc.R`
  - `modules/mod_SpiecEasi.R`
  - `modules/mod_heatmap.R`
- Added a root-level local dependency installer script:
  - `install.R`

### Changed
- Alpha diversity (`modules/mod_alpha.R`):
  - Updated bar-plot rendering to use facet-aware baseline minima, matching the taxa comparison bar-plot scale behavior.
  - Applied the same baseline logic to regular and `ggpattern` bar plots.
- Heatmap (`modules/mod_heatmap.R`):
  - Renamed `Cell Size` to `Plot Dimensions`.
  - Updated the section icon and moved advanced transform/correlation controls under `Advanced options`.
- Preprocessing (`modules/mod_preprocessing.R`):
  - Added a small visual gap between the `Select All` and `Unselect All` buttons.
- Grouping-dependent modules:
  - Reset subgroup-specific inputs when subgroup selection is disabled.
  - Renumbered visible controls after hiding subgroup-only controls.
  - Improved metadata column resolution for subgroup-aware workflows.
- Association biplot/file loading UI:
  - Refined compact sidebar text/placeholder styling and upload guidance.
- License:
  - Updated the MIT copyright holder to `Kangwon National University`.
- Local setup workflow:
  - Aligned dependency installation logic with Docker build strategy, including Bioconductor and GitHub package installation flow for `SpiecEasi`, `SPRING`, and `NetCoMi`.
  - `install.R`
- Documentation:
  - Split README usage guidance into `Use on Web` and `Run Locally`.
  - Standardized local quick-start sequence to `source("install.R")` then `shiny::runApp("app.R")`.
  - `README.md`

### Notes
- Detailed release notes: `docs/releases/2026-04-27.md`

## [2026-04-26]

### Added
- Added `All` as a default/selectable option for `2. Primary level to include` to align filtering behavior across:
  - `modules/mod_ancom.R`
  - `modules/mod_maaslin2.R`
  - `modules/mod_randomforest.R`
- Added a dedicated `Result` tab in Random Forest for model status/metrics output:
  - `modules/mod_randomforest.R`

### Changed
- Random Forest (`modules/mod_randomforest.R`):
  - Split display responsibilities:
    - Bottom `Random Forest Status` now shows sample-selection context only
    - `Result` tab now shows model status + model metrics
  - Replaced verbose `SampleID preview` with a concise pattern-goal description in status text
  - Added training-target context in status text (classification group list or target type)
  - Increased result panel display area in the `Result` tab
  - Made SHAP bar-plot fonts follow `Base Font Size` for row labels, column labels, and axis text (render + download)
- Heatmap (`modules/mod_heatmap.R`):
  - Added normalized metadata-column resolution fallback
  - Aligned primary-level behavior with `All` option handling
  - Expanded status/legend text for analysis scope and z-score/prevalence context
- ANCOM/MaAsLin2 (`modules/mod_ancom.R`, `modules/mod_maaslin2.R`):
  - Updated primary-level subset logic so `All` behaves as no strict primary-level equality filter
- Taxa comparison (`modules/mod_taxa_comparison.R`):
  - Improved selected-taxa ordering stability and faceted bar-scale behavior
- Preprocessing (`modules/mod_preprocessing.R`):
  - Applied full-row default selection when switching away from preprocessing without manual selection

### Notes
- Detailed release notes: `docs/releases/2026-04-26.md`

## [2026-04-25]

### Added
- Added `Jaccard` distance option in beta diversity and wired it through ordination/permanova displays:
  - `modules/mod_beta.R`
- Added prevalence-focused association mode in heatmap:
  - `Association mode: Abundance-based / Prevalence-based (binary)`
  - Binary-aware testing and reporting updates
  - `modules/mod_heatmap.R`

### Changed
- Beta diversity (`modules/mod_beta.R`):
  - Clarified Aitchison labeling as `Aitchison (CLR log(x+1) pseudocount)`
  - EnvFit label cleanup:
    - Removed `Taxa::` prefix from taxa labels
    - Removed group-name prefixes from factor arrow labels
    - Applied bold font to EnvFit labels
  - Added origin marker (dot at `(0,0)`) for EnvFit arrow vectors
  - Ensured Jaccard uses binary presence/absence transformation
- Heatmap (`modules/mod_heatmap.R`):
  - Added prevalence mode behavior for taxa/taxa and taxa/group association workflows
  - For prevalence + categorical groups, heatmap value changed to delta prevalence (`in-group - out-group`)
  - Disabled controls not applicable in prevalence mode (`Data transform`, `Correlation method`, `Value scale`)
  - Updated legend title text and styling for clearer mode-specific interpretation
- Taxa comparison (`modules/mod_taxa_comparison.R`):
  - Aligned taxa filtering p-value logic (`show_p_lt_0_05_only`) with selected statistical method and paired mode
  - Updated CLR y-scale handling to avoid clipping negative values
  - Unified box/bar plot y-axis scale basis while allowing bar rendering from axis baseline
  - Refined y-axis break/label formatting and auto-width scaling factor (`*10 -> *20`)
  - Restored visible boxplot outlier points
- Bar plot (`modules/mod_barplot.R`):
  - Added zero-sum-safe relative abundance normalization guards
- Alpha diversity (`modules/mod_alpha.R`):
  - Updated legend significance text to reflect 2-group vs 3+-group comparisons and selected correction method

### Fixed
- Fixed taxa selection reset bug in taxa comparison when changing secondary grouping with multiple taxa preselected:
  - `modules/mod_taxa_comparison.R`

### Notes
- Detailed release notes: `docs/releases/2026-04-25.md`

## [2026-04-24]

### Added
- Introduced a two-stage grouping workflow (Primary + Secondary) in:
  - `modules/mod_ancom.R`
  - `modules/mod_maaslin2.R`
  - `modules/mod_randomforest.R`
  - `modules/mod_sparcc.R`
  - `modules/mod_spieceasi.R`
  - `modules/mod_heatmap.R`

### Changed
- Updated ANCOM/MaAsLin2 group selector wording for clarity:
  - `Secondary group levels to include` -> `Comparison groups (levels)`
  - Placeholder updated to `Select two or more groups to compare`
- Reduced placeholder/wait-message font size across major modules (`graphics::text(..., cex = 0.85)`).

### Fixed
- Fixed table output overlapping legend/status UI in:
  - `modules/mod_ancom.R`
  - `modules/mod_maaslin2.R`

### Notes
- Detailed release notes: `docs/releases/2026-04-24.md`
