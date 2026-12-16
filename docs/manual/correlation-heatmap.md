# Association Heatmap

## Overview

Association Heatmap visualizes associations between taxa and metadata groups as a matrix.
The module supports abundance-based associations and prevalence-based binary associations.
Use the sample-level view to inspect individual samples, or the grouped view to compare groups and display significance marks.

## Quick Start

1. Choose a primary grouping variable and a sample or group view.
2. Under **Module Settings**, choose a taxonomic level and an association mode.
3. Inspect the heatmap legend and click a cell for its details.

The results update automatically when the analysis settings change.

## Inputs and Settings

### Primary Variable

- Defines the metadata variable used for group-aware association summaries.
- All primary levels are included. In **Individual Samples**, use **Group Display** to choose how to show them.
- Choose `All Metadata Variables` to test each selected variable separately against each taxon. All eligible variables start selected in `Metadata Variables`. `SampleID` is excluded.

### Secondary Variable

- Choose `None` to use the primary variable alone. In **Individual Samples**, a secondary variable adds labeled subpanels or a second color strip.
- In Group Summary, categorical secondary groups are compared within each primary panel. Panels share a color scale and secondary-column order.
- For a continuous secondary variable in Group Summary, the correlation pools samples with a recorded primary level.
- Small subgroup sample sizes can make associations unstable.

### Group Display

Set **Column View** to **Individual Samples** to use the **Group Display** dropdown.

- **Facets** (default) gives each primary group its own panel. A secondary variable divides each panel into labeled subpanels.
- **Group Color Bars** puts all samples on one axis. The primary strip appears above the heatmap, followed by the optional secondary strip. Each strip is 2.5 mm thick. The variable names appear in bold on the right, aligned with the taxon labels. They use the full **Base Font Size**. The spacing between strips adjusts with the font size. The legend identifies the group colors. Gray on a strip indicates missing metadata.

With **Swap XY Axes**, the strips move to the left and their names rotate 90° below them, alongside the taxon labels. The PNG uses the same layout.

Sample clustering is off by default. When enabled, the selected display and grouping variables determine which samples share a dendrogram.

| Group Display | Primary only | Primary and secondary |
| --- | --- | --- |
| Facets | Within each primary panel | Within each secondary subpanel of each primary panel |
| Group Color Bars | Across all samples | Within each primary group, allowing secondary levels to mix |

In **Facets**, select **Cluster Samples Within Groups**. In **Group Color Bars**, the checkbox reads **Cluster All Samples** or **Cluster Samples Within Primary Groups**, depending on whether you selected a secondary variable. The trees appear above the strips or to their left after swapping axes.

### Group type

- Options: `Auto`, `Continuous`, `Categorical`.
- `Auto` infers the group type from metadata values.
- Continuous and categorical groups are interpreted differently in association calculations and legends.

### Taxonomic level

- Available options are `Genus`, `Species`, and `Strain`, depending on the taxonomy table.
- Lower levels are more specific and sparse.
- Higher levels are usually more stable and readable.

### Association mode

- `Abundance-based`: uses abundance values.
- `Prevalence-based (binary)`: binarizes taxa to presence/absence before computing associations.
- Prevalence mode is useful when detection patterns are more relevant than abundance magnitude.

### Heatmap value scale

- `Raw`: shows the association values on the original module scale.
- `Z-score (by taxa)`: standardizes values by taxa to emphasize relative patterns.
- `Log color scale (%)`: emphasizes low relative abundances in TSS sample and categorical group views. The legend and cell labels use percentages and show 0% separately. The TSV reports the original proportions, and tests use the TSS values.
- Do not compare color intensity across heatmaps unless value scale and settings are the same.

### Advanced options

- `Data transform`: `Relative abundance (TSS)` or `Centered log-ratio (CLR)` for abundance-based calculations. TSS uses each sample's total count before the prevalence and Max Taxa filters in every view.
- `Correlation method`: `Pearson` or `Spearman` for abundance-based calculations.
- `Prevalence filter (%)`: removes low-prevalence taxa before heatmap construction.
- `Max taxa`: limits the number of taxa shown.
- `Selected taxa (optional)`: if selected, only those taxa are shown.
- **Row Clustering** and **Column Clustering** control clustering and the corresponding dendrograms. In **Individual Samples**, the control on the taxon axis clusters taxa. Use the separate sample clustering checkbox for the sample axis.
- `Color palette`: selects a diverging palette, including a colorblind-friendly option.
- **FDR Cutoff (q)** defaults to 0.05 in **Group Summary** and **All Metadata Variables**. It controls both **Significance Marks (\*)** and **Mask Non-Significant Cells (FDR)**. These options are unavailable in **Individual Samples**.
- In **Group Summary**, **Significance Marks (\*)** is on by default. An asterisk marks cells at or below the selected FDR cutoff. With masking enabled, cells above the cutoff or without a valid q-value are shown in gray.

For signed color scales that use a data-dependent range, the range is symmetric around zero and typically uses the 98th percentile of the absolute values of the displayed cells.

## Display Options

- **Cell Values** prints the displayed values inside the heatmap cells.

- **Plot Width (px)** and **Plot Height (px)** show the calculated dimensions. Edit either value directly under **Display Options**. Changes to the analysis settings, taxa selection, or axis orientation restore the calculated dimensions. Use **Base Font Size** to adjust text.
- The heatmap chooses an initial X-axis label angle when plot settings change. Use **X label angle** to choose **0°**, **45°**, or **90°** for the current heatmap. Resizing keeps the current angle.
- `Swap XY Axes` puts taxa in columns and row names on the right. Group labels and sample dendrograms move to the side. The plot and PNG follow the selected orientation. The matrix TSV lists taxa as rows.
- In dense sample views with swapped axes, the app may show labels for only some sample IDs while displaying every sample row.

## Results and Exports

Use **Plot (PNG)** to preserve the displayed order, color strips, and dendrograms. **Matrix (TSV)** exports the underlying values before display clustering and masking. Match rows and columns by their names when comparing the file with a clustered plot.

### Abundance-based mode

- Values summarize abundance-based association direction and magnitude.
- Positive values indicate positive association.
- Negative values indicate inverse association.
- The selected transform and correlation method affect the scale and interpretation.

### Prevalence-based mode

- Taxa are converted to binary present/absent values.
- For categorical groups, values reflect directional prevalence differences between group contexts.
- This mode answers detection-pattern questions rather than abundance-magnitude questions.

### FDR masking

- When enabled, non-significant cells are masked based on the selected q-value cutoff.
- Masking improves readability but can hide borderline cells.
- Report the q cutoff when exporting or presenting masked heatmaps.

### Dendrograms

- Row/column dendrograms cluster similar association profiles.
- Clustering is descriptive and depends on the selected values and scale.

### All Metadata Variables

- `Cell Color` defaults to `Effect direction and size`. Abundance uses correlation coefficients and prevalence uses log odds ratios. In the effect view, gray cells include overall tests of variables with three or more levels.
- An asterisk marks a cell at or below the FDR cutoff. FDR is recalculated across the selected variables and tested taxa whenever the variable selection changes.
- Click a cell for the test, q-value, effect, or level summaries. Use `FDR-adjusted significance` to color cells by `−log10(q-value)`, the value also reported in the matrix TSV.

### Taxa Comparison preview

- Click a taxon cell in **Group Summary** or **Individual Samples** to open a **Taxa Comparison** preview using the heatmap's samples and transformed values. The card shows the clicked cell's value and q-value when available. Plot brackets follow the Taxa Comparison pairwise settings.

### Unavailable tests in cell details

Click a cell to inspect its test. For grouped columns, **Selected heatmap cell** compares that group with the remaining groups in its panel. The preview brackets compare individual pairs. A cell test can succeed even when a pair has too few samples. Check **Statistical Test Notice** below **Detection Summary** for affected pairs.

In **All Metadata Variables**, the cell details explain missing test results, such as too few valid observations or a variable with only one observed value.

## Presets

### Preset A: Abundance association scan

- Association mode: `Abundance-based`
- Transform: `CLR`
- Correlation method: `Pearson` or `Spearman`
- Value scale: `Raw`
- FDR masking: off for first-pass exploration

### Preset B: Detection-pattern scan

- Association mode: `Prevalence-based (binary)`
- Moderate prevalence filter
- Value scale: `Raw`
- FDR masking: optional for report figures

### Preset C: Report-ready matrix

- Curated selected taxa
- FDR masking on with reported cutoff
- Larger cell dimensions for label readability

## Troubleshooting

- Comparing colors across heatmaps with different value scales or transforms.
- Treating masked cells as zero values; masked means not displayed under the selected FDR rule.
- Overloading too many taxa into one matrix.
- Interpreting association as causation.

## Reporting Checklist

- Primary/subgroup setup
- Group type
- Taxonomic level
- Association mode
- Transform and correlation method when abundance-based
- Prevalence filter and max taxa
- Value scale and displayed color range
- Whether FDR masking was used and the q cutoff
