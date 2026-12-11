# Preprocessing

## Overview

Applies sample/taxa filtering and selection before all downstream analyses.

## Quick Start

1. Set the minimum read count and select the samples to analyze.
2. Confirm the sample and group counts. Set **Plot Order** if needed.
3. Open an analysis tab to apply the selection.

### Screen for contaminants

1. Open **Contaminant Screening** above **Group-Based Toggle**. Choose the metadata column and the values that identify sequenced negative controls, such as extraction blanks.
2. Confirm the number of controls, choose a screening method, and click **Run Screening**.
3. Review the feature and sample read counts above the individual sample table. Click **Apply Filter** to use the previewed data in subsequent analyses.

## Inputs and Settings

### Contaminant Screening

- Each selected metadata value marks every matching sample as a negative control. All other loaded samples are treated as biological samples. Check the selected values before running the screen.
- All three methods start from the loaded ASV or OTU counts before sample selection, read capping, or taxonomic aggregation.
- **decontam (Prevalence)** compares detection in negative controls and biological samples. Features with a score below the classification threshold are candidates. The default threshold is 0.10.
- **MicrobIEM (Ratio)** divides each feature's mean relative abundance in negative controls by its mean in biological samples. Features above the ratio threshold are candidates when they also meet **Minimum NC Detection (%)**. Defaults are a ratio threshold of 1 and a minimum detection of 0%.
- **microDecon (Read Subtraction)** estimates and subtracts contaminant reads in each biological sample using the negative controls. The optional filters apply to features detected in the negative controls and are off by default. All biological samples form a single group for these filters.
  - **Filter by Detection** sets a feature to zero across the group when enough samples have zero counts after subtraction. **Zero-Count Sample Threshold (%)** starts at 70%. microDecon rounds the required sample count down and skips this rule for groups of four or fewer samples.
  - **Filter by Relative Abundance** sets a feature to zero across the group when its relative abundance is below **Minimum Group Relative Abundance (%)**, which starts at 0.005%.

### Sample filtering controls

- Removes samples by quality/coverage criteria.
- Directly changes group balance and statistical power.

### Selection state controls

- Sample selection applies when you switch to an analysis tab.
- **Cap Reads per Sample** is off by default. Enable it to subsample selected samples above the adjustable cap, which starts at 100,000 reads. The sample table shows original read counts.
- The selection summary box reports counts as `Total: N samples` and `Selected: M samples`.

## Display Options

### Selected Sample Read Counts

Expand **Selected Sample Read Counts** above the sample table to plot the samples currently selected in the table. Each bar's full height gives the original read count. The dashed line marks the minimum read count used for sample selection.

After **Apply Filter**, each bar separates the reads remaining after contaminant screening from the reads removed. Selected negative controls appear in gray when excluded by screening. Hover over a bar for its sample ID and read counts. The X-axis shows every sample ID when space allows and spaces out labels on narrower plots. Click a bar to deselect its sample, or reselect the sample in the table to show it again. The plot uses counts before **Cap Reads per Sample**.

### Plot Order

Open the collapsed **Plot Order** panel in Preprocessing. The title has a numbered-list icon. If you add `PAM_Cluster` in Beta Diversity, it becomes available here as a metadata column for ordering.

Use **Sample Order** to arrange sample axes, including samples within each Taxa Bar Plot panel.

- **Module default** restores each plot's own sorting options.
- **By metadata** sorts by the first selected column, then by the optional second column. For example, choose `SubjectID` and then `Visit` to keep each subject's visits together. Saved group level orders apply to these columns.

Check the sample order preview and click **Apply Sample Order**. The preview shows the first 12 entries for longer lists.

Use **Group Order** to arrange levels of a metadata variable on categorical axes and facets. Select a variable such as `Visit`, drag the levels into the desired order, and click **Apply Group Order**. You can also focus a list item and use the Up or Down key to move it. Each variable has its own setting. **Reset Group Order** restores the selected variable's default.

Numerical axes, categorical regression positions, and heatmap columns with clustering enabled follow their respective analysis settings. Plot order does not change model reference levels or comparison direction.

## Results and Exports

**Contaminant Review** opens after screening and can be collapsed. Its summary shows the method, thresholds, negative control count, excluded features, and reads removed from biological samples. The table shows the two most specific available taxonomic ranks and the evidence used by the selected method. It lists affected features by default. Select **Show all features** to include retained features.

The read removal total includes all biological samples. The feature table breaks it down by feature, and **Sample Read Counts** breaks it down by sample. Both tables show the largest removals first. Use **Feature TSV** or **Sample TSV** for the full results and settings.

Select a row in **Sample Read Counts** to see the features that lost reads in that sample. The detail table shows counts before and after screening and distinguishes partial removal from features reduced to zero. Use **Sample Detail TSV** to export the selected sample's detail.

**Apply Filter** sends the previewed counts to downstream analyses, excluding negative controls and samples or features left with zero reads. Running another method creates a new preview. Apply that preview to replace the active filter, or use **Undo Filter** to return to the loaded counts. The sample selection table continues to show the original samples and read counts. Its selected count reflects the samples eligible for analysis after screening.

Check the selection summary for the total and selected sample counts before moving to an analysis tab. Analyses use the applied sample selection and read cap.
