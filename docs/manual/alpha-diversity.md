# Alpha Diversity

## Overview

Alpha Diversity quantifies **within-sample diversity** and compares those values across groups.
This module supports four indices:
- `Observed`
- `Chao1`
- `Shannon`
- `Simpson (1-D)`

It also provides group-wise statistical comparisons with optional multiple-testing correction.

If `Within-Subject Pairing` is enabled and the selected subject ID has repeated measurements across the x-axis groups, the plot also draws subject-wise pairing lines and switches the statistical interpretation to paired logic.

## Quick Start

1. Choose the **Primary Variable**, then set the taxonomic level under **Module Settings**.
2. Select the diversity indices you want to compare.
3. Review the plot and rarefaction depth. Choose the appropriate test or pairing settings if needed.

The results update automatically when the analysis settings change.

## Inputs and Settings

### Primary Variable

- **What it controls**: Uses the selected variable on the X-axis when **Secondary Variable** is set to **(None)**. Otherwise, its levels define separate panels.
- **Effect of setting**:
  - Few levels (2-4): easier pairwise interpretation.
  - Many levels: more pairwise tests and denser p-value annotations.
- **Recommendation**:
  - Use the biologically primary variable (e.g., treatment, disease class).
  - Avoid ID-like columns.

### Secondary Variable

- **What it controls**: Uses the selected variable on the X-axis within each primary-variable panel.
- **Effect of setting**:
  - Helps separate subgroup patterns.
  - Reduces effective sample count per panel; significance can drop.
- **Recommendation**:
  - Enable only when subgroup interpretation is required.

### Index Selection (`Observed`, `Chao1`, `Shannon`, `Simpson`)

All four indices are selected by default. Expand **Index Selection** to change the selection.
- You can select one or multiple indices at once.
- **Effect of selecting multiple indices**:
  - Creates multi-index panel output.
  - Increases interpretation scope but also figure complexity.

#### Index meaning and when to use

- **Observed**
  - Definition: number of observed taxa/features (raw richness count).
  - Sensitive to sequencing depth and rare taxa detection.
  - Use when you want a direct richness count summary.
- **Chao1**
  - Definition: richness estimator that accounts for unseen taxa using rare-feature information.
  - Typically larger than Observed when many rare taxa exist.
  - Use when richness under-detection is a concern.
- **Shannon**
  - Definition: diversity metric combining richness and evenness.
  - Increases when community has both many taxa and balanced proportions.
  - Use as a balanced overall diversity index.
- **Simpson (1-D)**
  - Definition: dominance/evenness-sensitive diversity (higher = more even, less dominated).
  - More influenced by abundant taxa than very rare taxa.
  - Use when dominance structure is important.

### Within-Subject Pairing

- **What it controls**: Enables repeated-measures pairing by subject ID.
- **Effect of setting**:
  - On: subject-wise pairing lines can be drawn when repeated measurements exist, and pairwise statistics are interpreted as paired tests.
  - Off: independent-group comparison.
- **Important condition**:
  - Pairing is only used when the selected subject ID actually has repeated observations across at least two x-axis groups.
- **Recommendation**:
  - Enable only for longitudinal or matched-sample designs.

### Statistical Method

- **Independent groups**: `Wilcoxon`, `T-test`, `Kruskal-Wallis`
- **Paired groups**: `Wilcoxon signed-rank`, `Paired t-test`, `Friedman`
- **When to use**:
  - `Wilcoxon`: safer for non-normal/skewed distributions.
  - `T-test`: use when normality/variance assumptions are acceptable.
  - `Kruskal-Wallis`: omnibus-only fallback for independent-group comparisons.
- **Recommendation**:
  - Default to `Wilcoxon` for robust microbiome exploratory comparison.

### Pairwise Multiple Testing Correction

- **Options**: `None`, `Holm`, `BH`, `Bonferroni`
- **Effect of setting**:
  - `None`: most sensitive, highest false-positive risk.
  - `BH`: balanced FDR control, good default for screening.
  - `Holm`: stricter than BH, less strict than Bonferroni.
  - `Bonferroni`: very strict, lowest false positives, higher false negatives.
- **Recommendation**:
  - Use `BH` for routine reporting.

### Taxonomic Level

The default **ASV** setting calculates diversity from individual input features. Choose a rank from the uploaded taxonomy table to aggregate counts at that rank after rarefaction and before diversity indices are calculated. The plot title and **Data (TSV)** filename identify the selected level.

### Rarefaction Depth Rule

The figure legend reports the applied rarefaction depth in reads per sample. If the 100,000-read cap reduces the depth, the legend also reports the minimum sample depth before applying the cap.
- Alpha diversity is computed after rarefaction.
- The app uses:
  - `rarefaction depth = min(min(sample sums), 100000)`
- If raw minimum sample depth is above `100000`, the app caps to `100000` and shows this in the status text.

## Display Options

### Plot Type

- **Options**: `Violin plot` (default), `Box plot`, `Jitter plot`, and `Bar plot`.
- **Effect of setting**:
  - `Box plot`: shows distribution, spread, and outliers per group.
  - `Bar plot`: emphasizes group summary (mean-like view), less detail on dispersion.
  - `Violin plot` shows the estimated distribution, and `Jitter plot` shows individual sample values.
- **Recommendation**:
  - Statistical interpretation: `Box plot`
  - Presentation summary: `Bar plot`

### Color Palette

- **What it controls**: Group color mapping.
- Additional choices include Okabe–Ito, Pastel, Dynamic, Warm, and Cool.
- **Effect of setting**:
  - High-contrast palettes improve multi-group readability.
- **Recommendation**:
  - Keep a consistent palette across related figures.

### Use ggpattern (Bar plot)

- **What it controls**: Pattern fill in bars (bar plot mode only).
- **Effect of setting**:
  - Improves grayscale/print accessibility.
  - Can increase rendering complexity.

### p-value Bars

- **What it controls**: Whether pairwise comparison bars are drawn.
- **Effect of setting**:
  - Enabled: direct statistical overlay on plot.
  - Disabled: cleaner figure, no inline significance context.

### Only p-values < 0.05

- Active when p-value bars are enabled.
- **Effect of setting**:
  - Enabled: only significant comparisons displayed.
  - Disabled: all pairwise comparisons shown (can clutter plot).

### Significance Marks

- Active when p-value bars are enabled.
- **Effect of setting**:
  - Enabled: symbolic marks (compact display).
  - Disabled: numeric p-values in scientific notation with three significant digits for nonzero values.

### Plot Width / Plot Height / Base Font Size

- **What it controls**: readability of multi-group/multi-index output.
- The plot defaults to 500 × 700 px with a base font size of 14. **Dot Size** defaults to 4 and ranges from 0.5 to 10. The plot chooses an initial X-axis label angle when plot settings change. Use **X label angle** to choose **0°**, **45°**, or **90°** for the current plot. Resizing keeps the current angle.
- **Practical guidance**:
  - Many groups or long labels -> increase width.
  - Many selected indices -> increase height.
  - Presentation figure -> increase base font.

## Results and Exports

- Use **Plot (PNG)** to save the figure. **Data (TSV)** exports sample-level values for the selected diversity indices in long format. Select all the indices you want to compare before downloading. Both controls are in **Download** at the bottom of the left panel.

### Pairing and Test Behavior

- When `Within-Subject Pairing` is enabled:
  - Pairing lines are drawn only for subjects with repeated measurements across the selected x-axis groups.
  - Two-group comparisons use paired `t-test` or paired `Wilcoxon signed-rank test`.
  - Three or more x-axis groups use `Friedman test` for the overall repeated-measures comparison.
- When pairing is enabled but the data do not contain repeated measurements for the selected subject ID, the app keeps the comparison in the figure but indicates that pairing is not ready.

## Presets

### Interpretation Examples

#### Scenario A: Richness-focused question

- Use `Observed` + `Chao1`.
- Prefer `Box plot` to inspect group spread.
- Use `Wilcoxon` + `BH` for robust pairwise inference.
- If the design is repeated-measures, enable `Within-Subject Pairing` and provide the correct subject ID before interpreting the p-values.

#### Scenario B: Community balance question

- Use `Shannon` + `Simpson`.
- If one group is highly dominated by few taxa, Simpson often highlights it strongly.

#### Scenario C: Clean publication figure

- Use limited index set (1-2 indices).
- Turn on p-value bars, keep corrected method (`BH` or `Holm`).
- Increase width/height and base font for readability.
- For repeated-measures data, verify that pairing lines appear before finalizing the figure.

- Indices: `Chao1`, `Shannon`
- Plot type: `Box plot`
- Statistical method: `Wilcoxon`
- Multiple testing correction: `BH`
- p-value bars: On
- Show only p < 0.05: On

## Troubleshooting

- Comparing p-values without checking group sample sizes.
- Treating different indices as interchangeable evidence.
- Reporting uncorrected pairwise significance when many comparisons exist.
- Over-interpreting bar plots without distribution context.
