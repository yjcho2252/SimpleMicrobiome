# Taxa Comparison

## Overview

Use Taxa Comparison to compare selected taxa across groups or explore trends along a continuous metadata variable.

## Quick Start

1. Choose the primary grouping variable and taxonomic level.
2. Under **Module Settings**, select taxa and choose a transformation. Choose the statistical method under **Statistical Testing**.
3. Review the plot, detection summary, and statistical annotations.

The results update automatically when the analysis settings change.

## Inputs and Settings

### Primary Variable

- The primary variable defines the comparison axis when used alone. With a secondary variable, its levels define separate panels.
- **Interpretation impact**:
  - Defines all p-value contexts.
  - Wrong grouping variable = invalid biological interpretation.

### Secondary Variable

- The secondary variable defines the comparison axis within each primary-variable panel.
- **Interpretation impact**:
  - Helps stratified interpretation.
  - Can reduce per-cell sample size and lower power.

### Within-Subject Pairing

Enable **Within-Subject Pairing** to compare repeated samples from the same subject across conditions such as visits or treatment time points. The comparison uses the primary grouping variable by default and the secondary grouping variable when one is selected.

- **Two groups** require at least two subjects with observations in both groups after sample filtering. The selected statistical method runs as a paired t-test or paired Wilcoxon signed-rank test.
- **Three or more groups** require at least two subjects with observations in every comparison group for the overall Friedman test. Each pairwise test uses the subjects with observations in both groups being compared.
- When a subject has multiple samples in the same group, the tests use the median abundance for that subject and group.

### Subject Identifier

Use a separate metadata column such as `SubjectID`. Give every sample a unique `SampleID`, reuse the exact same `SubjectID` for all samples from one subject, and assign different IDs to different subjects. Rows with missing or empty subject IDs are excluded from paired tests.

| SampleID | SubjectID | Timepoint |
| --- | --- | --- |
| S01_Pre | P01 | Pre |
| S01_Post | P01 | Post |
| S02_Pre | P02 | Pre |
| S02_Post | P02 | Post |

For this example, set **Primary Variable** to `Timepoint`, leave **Secondary Variable** unset, enable **Within-Subject Pairing**, and select `SubjectID` under **Subject Identifier**.

### Regression Line / Group variable type / Regression method

- **Regression Line**:
  - When enabled, the plot automatically switches to `Scatter plot`.
  - Pairwise p-value bars are turned off while trend-line mode is active.
  - Facet-level trend q-values are shown as `q-value = ...`.
- **Group variable type**:
  - `Categorical`: group levels are encoded as ordered indices for trend fitting.
  - `Continuous (numeric)`: group values are converted to numeric directly.
- **Regression method**:
  - `Spearman` (default): uses a loess smoothing line for visualization.
  - `Pearson`: uses linear-model smoothing.
- **When disabled**:
  - The previously selected plot type is restored.
  - **p-value Bars** is re-enabled.
  - When pairing is enabled, the repeated-measures logic follows the same x-axis grouping used by the plot, and the overall test switches to `Friedman test` when there are 3 or more x-axis groups.

### Taxonomic Level

- Same interpretation principles as Bar plot.
- Lower ranks increase sparsity and multiple-testing burden.

### Taxa to Compare

- **What it controls**: Explicit taxon subset for testing/plotting.
- **Interpretation impact**:
  - Broad selection increases discovery chance but also testing burden.
  - Focused selection improves interpretability.

### Transformation

- **Options**:
  - `Centered log-ratio (CLR)`
  - `Relative abundance (TSS)`
  - `Log TSS (plot and tests)`
- **Interpretation impact**:
  - `CLR`: compositional-aware, centered log-ratio scale.
  - `Relative`: intuitive percent scale, but compositional constraints remain.
  - `Log TSS (plot and tests)` applies `log10(relative abundance % + 1)` before plotting and testing.
- **Recommendation**:
  - Primary inference: `CLR`
  - Communication figure: `Relative abundance (TSS)` with the `Y-axis Scale` that best shows the distribution.

### Minimum Prevalence for Testing

**Minimum Prevalence for Testing (%)** defaults to 10. It uses the percentage of samples in the comparison with a positive raw count at the selected taxonomic level. Set it to 0 to disable the filter. Taxa below the threshold can still appear in the plot. Overall, pairwise, and trend tests skip them before multiple testing correction. The Detection Summary below the plot reports overall counts before plot outlier exclusion and shows whether each taxon meets the prevalence threshold.

### Statistical Method

- **Wilcoxon** is selected by default. You can also choose **T-test**.
- **Selection logic**:
  - `Wilcoxon`: robust for non-normal/heavy-tailed data.
  - `T-test`: suitable when approximate normality assumptions are acceptable.

### Pairwise Multiple Testing Correction

- **Options**: `None`, `Holm`, `BH (FDR)`, `Bonferroni`.
- **Interpretation impact**:
  - `None`: highest sensitivity, highest false-positive risk.
  - `BH`: balanced default for microbiome screening.
  - `Bonferroni`: strict, low false positives, high false negatives.

## Display Options

### Show only q-value < 0.05

- **Options**: Enabled/Disabled.
- **Interpretation impact**:
  - Enabled: concise significant-only report, but hides near-threshold trends.
  - Disabled: full transparency, easier to assess effect landscape.
- **Calculation mode**:
  - The list includes taxa with a taxon-level p-value below 0.05 after the selected correction across taxa. With `None`, the list uses unadjusted p-values.
  - When `Within-Subject Pairing` is enabled and group count is 3 or more, overall group comparison uses `Friedman test` (repeated measures) instead of Kruskal-Wallis.
- **Important distinction**:
  - This option filters which taxa are included in the taxa-selection workflow.
  - It is separate from the p-value bar option below.

### Y-axis Scale

Available with `Relative abundance (TSS)`. Tick labels show the units of the selected scale.

- `Raw` (default) shows relative abundance as a percentage.
- `Square Root (Hellinger)` shows the square root of the relative abundance proportion.
- `Log TSS (Log10(% + 1))` shows `log10(relative abundance % + 1)`.

The plot applies the selected scale after calculating group summaries and regression fits. Statistical tests use values from the selected **Transformation**. The full-matrix downloads use counts or relative abundance percentages.

### Plot Type

- **Options**: `Violin plot` (default), `Box plot`, `Jitter plot`, `Bar plot`, and `Scatter plot`.
- **Dot Size** defaults to 4 and ranges from 0.5 to 10. **Base Font Size** defaults to 14. The plot chooses an initial X-axis label angle when plot settings change. Use **X label angle** to choose **0°**, **45°**, or **90°** for the current plot. Resizing keeps the current angle.
- **Interpretation impact**:
  - `Box plot`: shows distribution/spread/outliers.
  - `Bar plot`: emphasizes mean-level differences.
  - `Scatter plot`: emphasizes sample-level point structure; useful with trend lines.
- **Recommendation**:
  - Use box plot for statistical interpretation.
  - Use bar plot for summary presentation.

### Color Palette / Use ggpattern

- **Color Palette**: group visual distinction.
- **Use ggpattern (bar plot)**:
  - Adds pattern cues for accessibility/print contexts.
  - Slightly heavier rendering.

### p-value Bars and Significance Marks

- **p-value Bars**: toggles bracket annotations.
- **Only p-values < 0.05**: hides non-significant brackets after applying the selected pairwise multiple-testing correction.
- **Significance Marks**: converts numeric labels to symbolic marks.
- **Interpretation note**:
  - Numeric p-value labels use scientific notation with three significant digits for nonzero values.
  - Significance marks are better for compact slides.
  - If `Pairwise Multiple Testing Correction` is `None`, the displayed/filtering value is the raw pairwise p-value. Otherwise it is the adjusted pairwise p-value.

### Statistical Test Notice

When a requested test cannot produce a p-value, check **Statistical Test Notice** below **Detection Summary**. It lists the affected taxon, panel, and comparison. For example, a paired test needs at least two subjects with valid observations in both groups. A prevalence filter applies to the taxon across the selected samples.

Other comparisons still run. **Only p-values < 0.05** hides nonsignificant brackets but leaves these notices visible. Turning off **p-value Bars** removes pairwise notices. Trend tests have separate notices.

### Manual facet rows/cols (ncol/nrow)

- Enable **Manual Facet Rows/Cols** and set **Facet Columns (ncol)** or **Facet Rows (nrow)**. If both are set and the grid has too few cells, the app adds rows to fit every panel.
- **Use case**:
  - Standardize layout across figures for publication consistency.

### Plot Width / Height / Base Font Size

- Edit **Plot Width (px)** and **Plot Height (px)** directly under **Display Options**. Changes to the dataset, taxa selection, or facet layout restore the calculated dimensions.
- **Exclude outliers from plot** applies the 1.5 × IQR rule within each group and panel. The plot is recalculated from retained observations, and statistical tests for eligible taxa use observations before plot outlier exclusion. The Comparison Status box describes the rule when it is active.
- **Recommendation**:
  - Multi-taxa comparisons typically need larger width.
  - Increase base font for presentation exports.

## Results and Exports

Use the plot to compare groups and the Detection Summary to check which taxa meet the prevalence threshold for testing. Read significance annotations using the selected test and correction.

**Plot (PNG)** saves the figure. **Data (TSV)** exports the sample IDs, grouping variables, taxa, and abundance values used for the plot. The abundance column identifies the selected transformation. With a secondary variable and pairing enabled, the file also includes the subject identifier when available.

### Download Full Matrix

Use **Raw Counts (TSV)** or **Relative Abundance (TSV)** to export the full matrix at the selected taxonomic level. Each row represents a sample and each taxon has its own column. Relative abundance is expressed as a percentage of each sample's total. The export uses the data applied in **Preprocessing** and includes taxa outside the plot selection.

## Presets

- **Exploratory scan**. Use CLR, a box plot, Wilcoxon tests, and BH correction where appropriate.
- **Report summary**. Keep p-value bars visible, use BH or Holm correction, and increase plot size for readable labels.
