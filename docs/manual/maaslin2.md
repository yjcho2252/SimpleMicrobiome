# MaAsLin2 Manual

## Overview

MaAsLin2 fits multivariable association models between microbial features and metadata variables.
The module supports group contrasts and continuous primary predictors, with optional fixed covariates, interaction terms, and random effects.

## Quick Start

1. Choose the primary explanatory variable and taxonomic level.
2. Set the reference for categorical contrasts and select the analysis method.
3. Click **Run MaAsLin2** and review the coefficients and q-values.

## Inputs and Settings

### Primary explanatory variable

- Defines the main metadata variable used for analysis. Selecting a numeric variable opens **Treat as**, with **Continuous** selected by default.
- **Continuous** estimates the coefficient per one-unit increase. Choose **Categorical** to enable subgroup filtering and group comparisons.
- **Categorical** treats numeric values such as `0` and `5` as group labels. Text variables are treated as categorical.

### Select subgroup of primary explanatory variable

- Restricts the analysis to a selected primary level before model fitting.
- When subgroup mode is enabled, choose a categorical secondary grouping variable. Only levels observed in the selected subgroup are offered for comparison.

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

- Options: `q-value (FDR)` and `p-value`.
- This controls the volcano plot y-axis and the numeric labels shown on the bar plot.

### Prevalence filter

- Default: `5%`.
- Allowed UI range: `0-20%`.
- Taxa are retained only when prevalence is greater than the selected threshold in the included sample subset.
- Zero-variance taxa are removed after prevalence filtering.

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

Expand **Plot Size** under **Display Options** to edit the plot width and height in pixels.

## Results and Exports

### Summary Plot

- Rows show taxa and columns show model terms or contrasts. Tile colors represent model coefficients. A star marks a cell meeting the selected q-value threshold, and gray indicates an unavailable estimate.
- Set the q-value threshold and maximum taxa, then click a cell to see its coefficient and q-value. The preview and PNG download follow the left-panel **Display Options** settings.

### Volcano plot

- x-axis: log2FC for the selected comparison level against the reference level.
- y-axis: `-log10(q-value)` or `-log10(p-value)`, depending on the selected statistical metric.
- Positive log2FC means increased in the comparison level versus the reference level.
- For a continuous primary variable, the x-axis shows the model coefficient per one-unit increase in the predictor.

### Bar plot

- Bars show the top 10 significant taxa ranked by absolute log2FC.
- If no significant rows are available, the plot falls back to the top 10 finite log2FC rows.
- The number printed beside each bar is the selected statistical metric (`q-value` or `p-value`).
- For a continuous predictor, bars use the model coefficient and are ranked by its absolute magnitude.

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

- Direction is relative to the reference level for group contrasts. For continuous predictors, the coefficient describes a one-unit increase.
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
