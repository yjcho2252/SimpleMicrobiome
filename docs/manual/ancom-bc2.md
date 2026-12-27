# ANCOM-BC2

## Overview

ANCOM-BC2 performs differential abundance (DA) testing while accounting for compositional bias.
This module compares selected metadata levels and reports taxon-level log2 fold-change, p-values, q-values, and ANCOM-BC2 differential-abundance flags.

## Quick Start

1. Choose the primary explanatory variable and taxonomic level.
2. For categorical comparisons, choose the levels and reference.
3. Click **Run ANCOM-BC2** and review the Summary Plot and Table.

## Inputs and Settings

### Primary Explanatory Variable

- Defines the main metadata variable used for comparison.
- If subgroup mode is off, this variable is also the comparison variable.

### Select subgroup of primary explanatory variable

- Restricts the analysis to one selected primary level before fitting ANCOM-BC2.
- When subgroup mode is enabled, choose a categorical **Secondary Variable**. Only levels observed in the selected subgroup are offered for comparison.
- Narrow subsets reduce sample count and can destabilize model estimates.

### Explanatory variable levels to compare

- All available levels are selected by default. Remove any levels you want to exclude from the model.
- At least one non-reference level is required.
- A warning appears when the comparison variable has more than 10 observed levels. Review the sample counts before running the model.

### Reference level

- Defines the baseline group for log2FC contrasts.
- Positive log2FC means the taxon is increased in the comparison level relative to the reference level.
- Negative log2FC means the taxon is decreased in the comparison level relative to the reference level.

### Taxonomic level

- Options: `ASV`, `Genus`, `Species`, `Strain`.
- Higher ranks are usually more stable but less specific.
- Lower ranks are more specific but often sparser.

### Statistical metric

- Choose **Adjusted p-value (q)** (default) or **p-value**.
- This controls the volcano plot y-axis and the numeric labels shown on the bar plot.
- Switching the metric updates the plots without refitting. ANCOM-BC2 differential calls still use adjusted values.

### Prevalence filter

- The default is `10%`.
- Allowed UI range: `0-20%`.
- Taxa pass this filter when their prevalence in the included samples meets or exceeds the selected threshold.
- ANCOM-BC2 uses the same threshold as a fraction (`prv_cut = 0.1` by default).

### Zero-variance taxa removal

- Applied after prevalence filtering and before model fitting.
- Taxa with no remaining variation in the selected subset are removed.

### Structural zero handling

- **Detect structural zeros** (`struc_zero`) and **Apply lower-bound criterion** (`neg_lb`) both default to off.
- The lower-bound option is available only when detection is enabled.

### Significance threshold

The default is 0.05. Enter a value from 0.001 to 1. The threshold sets ANCOM-BC2 `alpha` and the volcano cutoff for the selected metric. Click **Run ANCOM-BC2** again after changing the threshold or correction method.

### Advanced options

- **Multiple Testing Correction** sets `p_adj_method`. Choose Holm (default), BH, BY, or Bonferroni.

- `Additional covariates for fix_formula`: metadata variables added as fixed effects.
- `Interaction terms for fix_formula`: selected interaction terms among fixed effects.
- `Random-effect grouping variables`: random intercept terms written as `(1|variable)`.
- `Enable ordered trend test`: runs ANCOM-BC2 trend testing only when enabled and at least three levels are selected.
- The formula preview shows the fixed and random model terms that will be used.

## Display Options

Expand **Plot Size** to adjust **Plot Width (px)** and **Plot Height (px)**. The initial size is 700 × 400 px. **Base Font Size** defaults to 11.

## Results and Exports

Under **Download**, choose **Heatmap (PNG)**, **Volcano plot (PNG)**, **Bar plot (PNG)**, or **Forest plot (PNG)** to save the corresponding figure. **Results table (TSV)** exports the processed results with p-values and q-values at their original precision. Other numeric columns are rounded to two decimal places.

### Summary Plot

- The heatmap compares adjusted log fold changes for up to 20 taxa across contrasts. An asterisk marks an ANCOM-BC2 differential call. The heatmap can be downloaded as PNG.

### Volcano plot

- x-axis: log2FC for the selected contrast against the reference level.
- y-axis: `-log10(q-value)` or `-log10(p-value)`, depending on the selected statistical metric.
- Dashed vertical lines mark `|log2FC| = 0.5`.
- The dashed horizontal line marks the selected significance threshold.

### Bar plot

- Bars show the top 10 taxa ranked by absolute log2FC.
- The primary selection is ANCOM-BC2 `diff = TRUE`, based on the adjusted value and the selected threshold.
- If no `diff = TRUE` taxa are available, the plot falls back to the top 10 taxa by absolute finite log2FC.
- The number printed beside each bar is the selected statistical metric (`q-value` or `p-value`).

### Forest plot

- Points show adjusted log fold changes for up to 10 taxa per contrast. Lines show approximate 95% Wald confidence intervals. Teal marks taxa that ANCOM-BC2 identifies as differentially abundant.

### Table

- Reports selected ANCOM-BC2 coefficient estimates, standard errors, W statistics, p-values, q-values, differential flags, contrast labels, and taxonomy fields.
- Select a row to see observed relative abundance for its reference and comparison groups. Numeric values in the table are displayed to two decimal places.

### Result Columns

#### feature_id

- The tested taxon or feature ID at the selected taxonomic level.

#### contrast

- The non-reference group level being compared against the reference level.

#### lfc

- Log2 fold-change for the contrast.
- Positive values indicate increase in the comparison group versus the reference group.
- Negative values indicate decrease in the comparison group versus the reference group.

#### se

- Standard error of the log2FC estimate.

#### W

- ANCOM-BC2 test statistic.

#### p_val

- Raw p-value.

#### q_val

- Multiple-testing adjusted p-value.
- This is the preferred significance value for reporting.

#### diff

- ANCOM-BC2 differential-abundance flag.
- In ANCOM-BC2 output this is based on whether the adjusted value is below `alpha`.

### Interpretation Workflow

1. Confirm the comparison variable, selected levels, and reference level.
2. Check sample counts in the status box.
3. Prioritize `diff = TRUE` and q-value significant taxa.
4. Interpret log2FC direction relative to the reference level.
5. Check whether results are robust to prevalence cutoff, covariates, and taxonomic level.

## Reporting Checklist

- Primary/subgroup setup and comparison variable
- Included levels and reference level
- Taxonomic level
- Prevalence cutoff
- Fixed effects, interactions, and random effects
- Whether ordered trend testing was enabled
- ANCOM-BC2 `alpha`
- Significant taxa with log2FC direction, q-values, and contrast labels
