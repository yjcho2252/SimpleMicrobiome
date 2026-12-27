# MaAsLin2

## Overview

MaAsLin2 fits multivariable association models between microbial features and metadata variables.
The module supports group contrasts and continuous primary predictors, with optional fixed covariates, interaction terms, and random effects.

## Quick Start

1. Choose the primary explanatory variable and taxonomic level.
2. Set the reference for categorical contrasts and select the analysis method.
3. Click **Run MaAsLin2** and review the coefficients and q-values.

## Inputs and Settings

### Primary Explanatory Variable

- Defines the main metadata variable used for analysis. Selecting a numeric variable opens **Treat as**, with **Continuous** selected by default.
- **Continuous** estimates the coefficient per unit or per standard deviation when standardization is enabled. Choose **Categorical** to enable subgroup filtering and group comparisons.
- **Categorical** treats numeric values such as `0` and `5` as group labels. Text variables are treated as categorical.

### Select subgroup of primary explanatory variable

- Restricts the analysis to a selected primary level before model fitting.
- When subgroup mode is enabled, choose a categorical **Secondary Variable**. Only levels observed in the selected subgroup are offered for comparison.

### Explanatory variable levels to compare

- All available levels are selected by default. Remove any levels you want to exclude from the model.
- Select at least two levels, including the reference. A warning appears when the comparison variable has more than 10 observed levels. The variable remains selectable.
- The reference level must be one of the selected levels.

### Reference level

- Defines the baseline level for model contrasts.
- Positive log2FC means increased in the comparison level versus the reference level.
- Negative log2FC means decreased in the comparison level versus the reference level.

### Taxonomic level

- Options: `ASV`, `Genus`, `Species`, `Strain`.
- Higher ranks are usually more stable; lower ranks are more specific and sparse.

### Statistical metric

- Choose **Adjusted p-value (q)** or **p-value**.
- This controls the volcano plot y-axis and the numeric labels shown on the bar plot.

### Prevalence filter

- The default is `10%`.
- Allowed UI range: `0-20%`.
- Taxa are retained only when prevalence is greater than the selected threshold in the included sample subset.
- The app removes zero-variance taxa first and passes the selected cutoff to MaAsLin2 as a fraction (`min_prevalence = 0.1` by default).
- **Minimum Abundance (Reads)** defaults to 0. Only read counts above this value count toward prevalence. For example, a threshold of 2 requires at least 3 reads. Retained taxa keep their original counts.

### Advanced model settings

- **Multiple Testing Correction** defaults to BH. BY, Holm and Bonferroni are also available. Holm and Bonferroni control the family-wise error rate.
- **Standardize Continuous Variables** is off by default. Enable it to scale numeric predictors by their standard deviations before fitting. Run the analysis again after changing model settings.

### Analysis method and automatic normalization/transform

- Options: `LM` and `ZINB`.
- The module does not expose normalization and transform as separate user controls.
- They are selected automatically from the analysis method:

| Analysis method | MaAsLin2 normalization | MaAsLin2 transform |
|---|---|---|
| `LM` | `TSS` | `LOG` |
| `ZINB` | `NONE` | `NONE` |

- These settings affect coefficient scale and should be reported with MaAsLin2 results.

### Fixed effects, interactions, and random effects

- `Additional covariates for fixed effects`: metadata variables added to the fixed-effect model.
- `Interaction terms for fixed effects`: selected interaction terms are expanded into derived metadata columns before fitting.
- `Random effects`: metadata grouping variables passed to MaAsLin2 as random effects.
- The model formula preview shows the applied fixed effects, selected interactions, and random effects.

## Display Options

Expand **Plot Size** to adjust **Plot Width (px)** and **Plot Height (px)**. The initial size is 700 × 400 px. **Base Font Size** defaults to 11.

## Results and Exports

Under **Download**, use **Heatmap (PNG)**, **Volcano plot (PNG)**, **Bar plot (PNG)**, or **Forest plot (PNG)** to save a figure. **Results table (TSV)** exports the results table with p-values and q-values at their original precision. Other numeric columns are rounded to two decimal places.

### Summary Plot

- Rows show taxa and columns show model terms or contrasts. Tile colors represent model coefficients. A star marks a cell meeting the selected q-value threshold, and gray indicates an unavailable estimate.
- Set the q-value threshold and maximum taxa, then click a cell to see its coefficient and q-value. The preview and PNG download follow the left-panel **Display Options** settings.

### Volcano plot

- x-axis: log2FC for the selected comparison level against the reference level.
- y-axis: `-log10(q-value)` or `-log10(p-value)`, depending on the selected statistical metric.
- Positive log2FC means increased in the comparison level versus the reference level.
- Continuous predictors use the fitted coefficient scale. The minimum absolute effect defaults to 0 for continuous predictors and 0.5 for categorical comparisons.
- The volcano and bar plots use the selected metric below the display threshold (default 0.1). Volcano colors also require a nonzero effect meeting the absolute effect cutoff. These display settings do not require refitting.
- Both axes include all finite estimates. A caption identifies the display height for exact zero p-values or adjusted p-values.

### Bar plot

- Bars show the top 10 significant taxa ranked by absolute log2FC.
- If no significant rows are available, the plot falls back to the top 10 finite log2FC rows.
- The number printed beside each bar is the selected statistical metric (`q-value` or `p-value`).
- For a continuous predictor, bars use the model coefficient and are ranked by its absolute magnitude.

### Forest plot

- Points show regression coefficients and lines show approximate 95% Wald confidence intervals. Each panel shows up to 10 taxa ranked by absolute coefficient, regardless of the display threshold.
- The intervals do not account for multiple testing. Use q-values to assess significance across taxa.

### Table and Association Detail

- The table reports coefficient estimates, significance values, and taxonomy fields. Group results also include contrast labels and transformed effect sizes.
- Numeric values in the table are displayed to two decimal places.
- Select a row to see sample-level values below the table. Categorical contrasts show a boxplot with sample points for the reference and comparison groups. Continuous predictors show a scatter plot.
- The graph uses sample values on the model input scale. The displayed coefficient and q-value come from the fitted model. The graph follows the left-panel width, height, and base font size.

### Result Columns

#### Feature / taxon

- Microbial feature tested in the model.

#### Metadata / variable

- Predictor associated with the reported coefficient.
- With covariates, the coefficient is conditional on the other model terms.

#### Coefficient / log2FC-style effect

- Direction is relative to the reference level for group contrasts. For continuous predictors, check the standardization setting before interpreting a coefficient.
- Magnitude depends on the automatic normalization/transform and selected analysis method.

#### p-value

- Unadjusted evidence level.
- Useful for screening but not sufficient alone for high-dimensional reporting.

#### q-value

- Multiple-testing adjusted p-value.
- Preferred significance value for reporting.

### Interpretation Workflow

1. Confirm the primary variable and its interpretation. For categorical predictors, check the selected levels and reference.
2. Confirm analysis method and the automatic normalization/transform it implies.
3. Check sample counts and prevalence filtering.
4. Interpret the coefficient relative to the reference level or per unit of the continuous predictor.
5. Prioritize q-value significant associations.
6. Review covariates, interactions, and random effects for biological and statistical plausibility.

## Reporting Checklist

- Primary/subgroup setup and comparison variable
- Included levels and reference level
- Taxonomic level
- Analysis method
- Automatic normalization and transform
- Prevalence cutoff
- Fixed effects, interactions, and random effects
- Significant associations with coefficient direction and q-values
