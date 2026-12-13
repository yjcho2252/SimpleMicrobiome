# Taxa Bar Plot

## Overview

Use Taxa Bar Plot to compare the relative abundance and composition of taxa across samples or groups.

Taxa Bar Plot subsamples samples above 2,000 reads to that depth. Samples at or below 2,000 reads retain their counts.

## Quick Start

1. Choose a **Primary Variable** and a **Taxonomic Level**.
2. Under **Module Settings**, choose a display mode and a limit or threshold for the taxa shown.
3. Inspect the stacked bars and use **Download Full Matrix** if you need the underlying matrix.

The results update automatically when the analysis settings change.

## Inputs and Settings

### Primary Variable

- The primary variable defines the main groups. In **Sample Level** mode, **Group Display** shows them as separate panels or color strips.
- **If changed**:
  - Group with many levels -> more facets, smaller panel area.
  - Group with 2-3 levels -> clearer side-by-side interpretation.
- **Current selector behavior**:
  - `SampleID` is selectable.
  - `None` displays all samples in a single panel.
  - If variables other than `SampleID` exist, a non-`SampleID` variable is used as the default.
- **Recommendation**:
  - Use biologically primary factor (e.g., treatment, disease status).
  - Avoid IDs or high-cardinality columns.

### Secondary Variable

- **What it controls**: Additional stratification layer (typically color/order context).
- **If changed**:
  - Adds subgroup structure but can make legend crowded.
  - Useful for nested designs (e.g., Treatment within Timepoint).
- **Current selector behavior**:
  - `SampleID` is selectable unless already used as primary grouping.
  - `None` remains the default selected option.
- **Recommendation**:
  - Keep levels limited.
  - Use only when subgroup interpretation is needed.

### Taxonomic Level

- **Common choices**: Phylum/Class/Order/Family/Genus/Species (module-dependent availability).
- **Interpretation impact**:
  - Higher rank (e.g., Phylum): stable, broad signal, less detail.
  - Lower rank (e.g., Genus/Species): detailed but sparse/noisier.
- **Recommendation**:
  - Start at `Genus` for balance.
  - Move to higher level if plot is too fragmented.

## Display Options

### Plot Display Mode

- **Options**:
  - `Sample Level`: each sample shown individually.
  - `Group Mean`: group-averaged composition.
- **Interpretation impact**:
  - `Sample Level` preserves within-group variability.
  - `Group Mean` suppresses variance and shows trend only.
- **When to use**:
  - Early QC/exploration: `Sample Level`
  - Summary figure for report: `Group Mean`

### Group Display

In **Sample Level**, use the **Group Display** dropdown to choose how to show groups.

- **Facets** (default) splits the chart into panels by primary group.
- **Group Color Bars** shows all samples on one axis. Each selected variable adds a color strip above the samples, with its name on the left. When both variables are selected, the primary strip appears above the secondary strip. Selecting only a secondary variable produces one strip.

The group color keys appear separately from the taxa legend. Gray on a strip indicates missing metadata. PNG exports preserve the strip colors and variable names.

### Primary Sort

Most sorting options apply within each primary group. For **Hierarchical Clustering**, the scope depends on **Group Display** and the selected variables.

- **Options**:
  - `Top Taxa Abundance`
  - `Sample Name`
  - `Metadata Variable`
  - `Hierarchical Clustering`
- **Interpretation impact**:
  - Sorting changes visual pattern readability, not underlying data.
  - `Top Taxa Abundance` emphasizes dominant-taxa gradient.
  - `Sample Name` is best for reproducible fixed ordering.
  - `Metadata Variable` aligns bars with a specific covariate trend.
  - **Hierarchical Clustering** uses Bray–Curtis distance and average linkage on the complete composition at the selected rank before applying the taxa display limit.

| Group Display | Primary only | Primary and secondary |
| --- | --- | --- |
| Facets | Within each primary panel | Within each primary panel |
| Group Color Bars | Across all samples | Within each primary group, allowing secondary levels to mix |

Without a primary variable, clustering includes all selected samples in one tree. Samples with no counts at the selected rank appear at the end of their group or at the end of the shared axis when clustering across all samples.

The dendrogram appears above the bars in each panel or above the color strips on the shared axis. An explicit sample order from **Preprocessing → Plot Order** takes precedence and disables hierarchical clustering.

### Secondary Sort

- **Options**:
  - `None`
  - `Top Taxa Abundance`
  - `Sample Name`
- **Use case**:
  - Resolves tie/within-bin order after metadata-based primary sorting.

### Taxa Display Mode

- **Options**:
  - `Top N Taxa`
  - `Abundance Threshold`
- **What it controls**: Which taxa are shown explicitly instead of being aggregated into `Others`.
- **Interpretation impact**:
  - `Top N Taxa`: displays the highest-ranked taxa across all selected samples or within each group.
  - `Abundance Threshold`: adaptive view that keeps all taxa above a chosen mean-abundance cutoff.
- **Practical range**:
  - `Top N Taxa`: 10-20 for exploration, 20-30 for denser summaries.
  - `Abundance Threshold`: 0.5-2.0% for most summary plots, depending on sparsity.

### Taxa Numbers to Display / Abundance Threshold

- **What it controls**:
  - `Top N Taxa` mode uses the selected count.
  - `Abundance Threshold` mode uses the selected mean-abundance percentage.
- **Interpretation note**:
  - Mean abundance is computed on the relative-abundance scale after sample normalization.
  - Under `Select top taxa from`, `All selected samples` ranks taxa by their mean relative abundance across all selected samples. `Each group` ranks taxa by their mean relative abundance within each group. The common legend includes taxa selected in any group and can contain more than N taxa.
  - Under `Threshold applied to`, `Mean in at least one group` displays a taxon if its mean relative abundance meets the threshold in any group. `Mean across selected samples` uses the overall mean.
  - With a secondary grouping variable, each primary and secondary group combination is evaluated separately for group-based selection.

### Taxa Rank to Display

- **Options**:
  - `Full Hierarchy`
  - `Current Rank`
- **Interpretation impact**:
  - `Full Hierarchy`: less ambiguity, longer labels.
  - `Current Rank`: compact legend, possible duplicate names across lineages.

### Color Palette

- **What it controls**: Taxa color mapping.
- **Polychrome 36** offers up to 35 distinct colors for taxa and reserves light gray for **Others**. Additional taxa use HCL colors.
- **Okabe–Ito** works well for plots with up to eight taxa.
- **Interpretation impact**:
  - High-contrast palette improves multi-taxa discrimination.
  - Poor contrast can create false visual grouping.
- **Recommendation**:
  - Keep one palette fixed across related figures for consistency.

### Plot Width / Height / Base Font Size

- **What it controls**: Figure readability.
- The plot starts with an automatically calculated width and a height of 400 px. Under **Display Options**, edit **Plot Width (px)** or **Plot Height (px)** directly. Changes to the plot data or layout settings restore the default dimensions. The base font defaults to 10 pt.
- The legend stays to the right. Automatic sizing reduces the plot width to make room for the legend. If the plot and legend still exceed the available width, scroll horizontally to see the rest.
- Hover over a bar segment to see its taxon and relative abundance. Click a legend item to highlight it across panels.
- **Guideline**:
  - Many taxa or facets -> increase width/height.
  - Long taxon names -> increase width and/or reduce displayed taxa.

## Results and Exports

Each bar shows relative abundance. Hover over a segment for the taxon and its abundance, or select a legend item to highlight that taxon.

Use **Plot (PNG)** to save the chart. **Matrix (TSV)** exports the abundance data behind the chart in long format, with one row per sample or group and displayed taxon category. The export reflects the display limit and includes `Others` when applicable.

### Download Full Matrix

Use **Raw Counts (TSV)** or **Relative Abundance (TSV)** to export the full matrix at the selected taxonomic level. Each row represents a sample and each taxon has its own column. Relative abundance is expressed as a percentage of each sample's total. The export uses the data applied in **Preprocessing**, including any read cap set there. It includes taxa beyond the plot's display limit and uses counts before the bar plot's 2,000-read subsampling.

## Presets

- **Exploratory scan**. Choose **Sample Level**, **Genus**, and a top-15 taxa limit.
- **Report summary**. Choose **Group Mean**, show the top 10–15 taxa, and use full hierarchy labels to disambiguate names.
