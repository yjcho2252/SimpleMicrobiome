# SimpleMicrobiome Guide

## v1.4.3 Highlights

- Open **Forest plot** in **MaAsLin2** or **ANCOM-BC2** to compare effect estimates and approximate 95% confidence intervals. Select **Download → Forest plot (PNG)** to save the figure.

## v1.4.2 Highlights

- Enable **Within-Subject Pairing** in **Alpha Diversity** or **Taxa Comparison** to see paired test names. For three or more groups, use the Friedman test for the overall comparison.
- Open **Citation → Software Versions** to check package versions by module. Select **Download Session Info (.txt)** to save the app and R environment details.

## v1.4.1 Highlights

- Select **Beta Diversity → Dissimilarity** to view each sample’s mean distance within or between groups.
- In **Preprocessing**, drag column headers to reorder metadata and click a tag icon to set sample labels for plots.
- Review explanations for unavailable tests in **Taxa Comparison** and heatmap details. Set the significance threshold and multiple testing correction in **ANCOM-BC2**.

## v1.4.0 Highlights

- Open **Taxa Profiles → Taxonomic Tree** to compare groups and trace significant taxa through their lineages.
- Edit sample metadata in **Preprocessing**. Review the new filtering and model options in **ANCOM-BC2**, **MaAsLin2** and **MaAsLin3**.

## v1.3.8 Highlights

- In **Beta Diversity**, add cluster assignments to session metadata or download them. Review permutation details under **Global BEST**.
- Plot controls, analysis settings, and progress messages are more consistent across modules.
- In **Citation**, use the reference numbers beside each feature name to find the corresponding entries.

## v1.3.7 Highlights

- Cluster samples within primary groups in Taxa Bar Plot and display group metadata as facets or color strips.
- See clearer status messages during app startup and while plots refresh after data changes.
- Plot widths are more consistent across modules, and UpSet plots have improved spacing.

## v1.3.6 Highlights

- **Preprocessing** supports three contaminant screening methods with preview, apply, and undo.
- Plot read counts for selected samples and review feature-level removals by sample.
- **Data Loading** includes a mock example with negative controls. Module guides now follow a common structure.

## v1.3.5 Highlights

- Save loaded data in your browser and restore it on a later visit.
- Adjust plot dimensions through updated **Display Options**.
- Choose a taxonomic rank in **Alpha Diversity** or export full matrices from **Taxa Bar Plot** and **Taxa Comparison**.

## v1.3.4 Highlights

- Plot legends explain the active display and significance settings.
- Alpha Diversity and Taxa Comparison use scientific notation for numeric p-value labels.
- Association Heatmap previews explain significance for the selected cell and pairwise brackets.

## v1.3.3 Highlights

- Taxa Comparison uses a 10% minimum detection prevalence by default for statistical tests and shows overall detection counts.
- Association Heatmap previews use the heatmap's transformed values and show pairwise brackets according to Taxa Comparison settings.
- Supported plots choose an initial X-axis label angle and keep it during resizing. Loading indicators are more consistent across analysis views.

## v1.3.2 Highlights

- Click a taxon cell in Association Heatmap's **Group Summary** or **Individual Samples** view to open a **Taxa Comparison** preview below the heatmap.

## v1.3.1 Highlights

- Check the **Analysis queue** heading to see whether your latest active job is waiting, next in line, or in progress. Expand it to see the status of all your active jobs and estimated start times when available.
- Plot loading messages are clearer, and Taxa Comparison reuses statistical results when possible.

## v1.3.0 Highlights

- Analyses use a shared background queue. Automatic analyses submit jobs when needed. For other analyses, click **Run**.
- The **Analysis queue** panel shows your job status, position, and elapsed wait. Estimated start times appear when enough timing history is available.
- Beta Diversity offers **BIOENV** and a Global BEST permutation test. Association Heatmap offers a logarithmic color scale for relative abundance.

## v1.2.4 Highlights

- Use **All Metadata Variables** in Association Heatmap to compare selected variables with taxa. Use **Swap X and Y Axes** to change the orientation of any heatmap view.
- Beta Diversity adds pairwise PERMDISP. Beta Diversity and Constrained Ordination offer **Marginal Density**.
- ANCOM-BC2 and MaAsLin2 show model results in a **Summary Plot** heatmap.

## v1.2.3 Highlights

- Beta Diversity offers optional Pairwise PERMANOVA with Holm-adjusted p-values.
- Taxa Bar Plot, Taxa Comparison, and Association Heatmap reuse data or reduce the amount prepared for plotting.
- Find IndVal method references in the **Citation** tab.

## v1.2.2 Highlights

- Preprocessing offers an optional read cap, and Core Taxa results include group mean relative abundance.
- Alpha Diversity and Association Heatmap have updated analysis and plot controls.

## v1.2.1 Highlights

- Alpha and Beta Diversity exports are in the left settings panel. Use **Analysis Method** in Beta Diversity to switch between PCoA and NMDS.
- The manual index links directly to Taxa Bubble Plot, Taxa Correlogram, and Core & Indicator Taxa.

## v1.2.0 Highlights

- Taxa Profiles includes Taxa Bubble Plot for comparing abundance and prevalence across groups.
- Association includes Taxa Correlogram for pairwise correlations and Core & Indicator Taxa for group overlap and indicator analysis, alongside Association Heatmap.
- On larger screens, scroll settings and results independently. Figure legends and status cards appear in the results panel.
- Data Loading accepts QZA feature and taxonomy files through the configured converter and Excel files for metadata.

## Module Guides
- [Data Loading](/manual/data-loading.html)
- [Preprocessing](/manual/preprocessing.html) includes **Edit Metadata** for correcting values, adding columns, editing multiple samples, and exporting a draft.
- [Taxa Bar Plot](/manual/taxa-bar-plot.html)
- [Taxa Bubble Plot](/manual/taxa-bubble-plot.html)
- [Taxonomic Tree](/manual/taxonomic-tree.html)
- [Taxa Comparison](/manual/taxa-comparison.html)
- [Alpha Diversity](/manual/alpha-diversity.html)
- [Beta Diversity](/manual/beta-diversity.html)
- [Constrained Ordination](/manual/association-biplot.html)
- [ANCOM-BC2](/manual/ancom-bc2.html)
- [MaAsLin2](/manual/maaslin2.html)
- [MaAsLin3](/manual/maaslin3.html)
- [Random Forest](/manual/random-forest.html)
- [SparCC](/manual/sparcc.html)
- [SPIEC-EASI](/manual/spieceasi.html)
- [Association Heatmap](/manual/correlation-heatmap.html)
- [Taxa Correlogram](/manual/taxa-correlogram.html)
- [Core & Indicator Taxa](/manual/upset-plot.html)

## Quick Goal-Based Path
- **Start-to-finish first analysis**:
  - Data Loading -> Preprocessing -> Taxa Bar Plot or Taxa Bubble Plot -> Alpha/Beta Diversity
- **Differential abundance focus**:
  - ANCOM-BC2, MaAsLin2, or MaAsLin3
- **Prediction focus**:
  - Random Forest
- **Network focus**:
  - SparCC + SPIEC-EASI
- **Association visualization focus**:
  - Association Heatmap for taxa and metadata, Taxa Correlogram for taxon pairs, or Core & Indicator Taxa for shared taxa and group indicators.
- **Constrained community analysis**:
  - Constrained Ordination under Diversity

## Notes
- Settings and default values may evolve with UI updates.
- When reporting results, include key parameter settings from each module.

## Cite SimpleMicrobiome

If you use SimpleMicrobiome in your research, please cite the following article.

Na, S.-I., Kim, J., Kim, S.-Y., Park, J., & Cho, Y.-J. (2026). SimpleMicrobiome: An integrated web-based platform for streamlined microbiome data analysis and visualization. *Journal of Microbiology, 64*(9), e2606011. [View article (DOI: 10.71150/jm.2606011)](https://www.jmicrobiol.or.kr/journal/view.php?number=3102)

The app's first screen and Citation tab both display this citation. Under **Method References** in **Citation**, match the numbers beside each feature to the numbered references in the same module section. For example, **Data Loading / Preprocessing** lists separate references for decontam, MicrobIEM, and microDecon. Cite the method you used.
