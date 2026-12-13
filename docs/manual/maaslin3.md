# MaAsLin3

## Overview

MaAsLin3 tests microbial abundance and prevalence associations with metadata. Abundance describes how much of a feature is observed among samples where it is detected. Prevalence describes the likelihood of detection. Both models are fitted when you click **Run MaAsLin3**.

## Quick Start

1. Choose the primary explanatory variable and how it should be treated.
2. Choose the taxonomic level and set the comparison levels and reference when applicable.
3. Click **Run MaAsLin3** and inspect the abundance and prevalence results.

## Inputs and Settings

- **Primary Explanatory Variable**. Choose the metadata variable of interest. For a numeric variable, **Treat as** defaults to **Continuous**. Choose **Categorical** for numeric group codes such as 0 and 5.
   - Enable **Select subgroup of primary explanatory variable** to restrict the analysis to one primary-variable level. Then choose the **Primary explanatory level to include** and a categorical **Secondary Variable**. The primary variable is used only as a sample filter, and the secondary variable becomes the variable tested by MaAsLin3.
- **Explanatory variable levels to compare**. For categorical predictors, all observed levels start selected. Keep at least two. A warning appears above 10 observed levels, and you can still select and analyze the variable.
- **Reference level**. Choose a baseline from the included levels for ordinary categorical contrasts. Group tests and ordered contrasts use their own comparison rules.
- **Taxonomic level**. Choose a taxonomic rank or **Feature level** to analyze individual input features.
- **Significance threshold (q)**. Sets the significance threshold for the summary plot and the table's significance filter. The default is 0.1.
- **Prevalence Filter (%)** defaults to 10%. Features must be detected in more than the selected percentage of samples.
- **Zero Threshold (%)** defaults to 0%. Relative abundances at or below this percentage are treated as undetected. For example, enter 0.01 for 0.01% relative abundance.

### Advanced Options

- **Additional covariates**. Add metadata variables to adjust for.
- **Interaction terms**. Select pairs of included fixed effects. Variables used in group tests or ordered contrasts cannot also enter an interaction.
- **Random intercepts**. Select one or more grouping variables with repeated observations.
- **Adjust for input read depth**. Adds sample total reads as a covariate when depths differ. This is enabled by default. The covariate is skipped when depth is constant, including after fixed-depth subsampling.
- **Group tests**. Test a categorical fixed effect as a whole. An overall test has no single directional effect size.
- **Ordered contrasts**. Select a categorical fixed effect and supply its levels from lowest to highest. The model compares adjacent levels.
- **Matched strata**. Select one matching variable. The primary predictor must vary within at least one retained stratum. This setting cannot be combined with random intercepts.

The preview lists any primary-variable subgroup filter, the explanatory variable being tested, selected terms, read depth adjustment, and the sample count used for analysis. The module uses TSS normalization, log transformation, and standardized numeric covariates.

- **Multiple Testing Correction** defaults to BH. BY, Holm and Bonferroni are also available.
- **Median Comparison for Abundance** is on by default. **Median Comparison for Prevalence** is off. Each option tests coefficients against the median across features for that term when enabled, or against zero when disabled.
- **Augment Prevalence Model** is on by default to stabilize logistic fits when detection separates groups.

After a run, the status panel counts filtered taxa separately for each primary term and model. **Valid** counts taxa with a finite individual q-value. **Unavailable** includes missing or unestimable results. **Significant** counts valid results at or below the run's q threshold. Table filters and joint tests do not change these counts.

## Display Options

Under **Display Options**, expand **Plot Size** to set **Plot Width (px)** and **Plot Height (px)** for both figures. Plot width also sets the maximum width of the Results Table and Association Detail. **Base Font Size (pt)** defaults to 10.

## Results and Exports

### Summary Plot

The package-generated summary shows coefficient plots for up to two leading comparison terms by default and a heatmap for remaining terms where available. Heatmap stars indicate small individual q-values. Choose **Summary plot (PNG)** for a raster image or **Summary plot (PDF)** for a vector figure. Both use the current plot settings.

### Results Table

Switch among **Abundance**, **Prevalence**, and **All results**. **Show only the primary variable** is on by default. Clear it to review other model terms. The volcano plot has its own independent checkbox.

Enable **Significant results only** to filter rows at the selected q threshold. Under **Significance test**, **Individual** uses the q-value for the specific model and **Joint** uses evidence across both models. **Full results (TSV)** downloads the complete package output regardless of these display filters.

The status panel is below the result tabs. Numeric table values are displayed to two decimal places.

Abundance effect sizes are relative abundance fold changes, and prevalence effect sizes are detection odds ratios. For standardized continuous predictors, effects are per standard deviation. Review model fitting warnings before interpreting an estimate.

### Association Detail

Select a table row for an ordinary main effect to see observed sample values alongside the adjusted model effect and individual q-value. The detail card shows two 300 px high plots side by side when space allows and stacks them on narrower screens.

| Predictor | Abundance | Prevalence |
|---|---|---|
| Categorical | Boxplot with detected sample points | Detection percentage and detected/total count by group |
| Continuous | Scatter plot for detected samples | Predictor distribution for detected and undetected samples |

Interaction estimates, group tests, and ordered contrasts are available in the results table. Changing input data or model options requires a new run.

### Volcano Plot

Abundance and prevalence are shown in separate panels. The X-axis is the coefficient minus its tested null value, and the Y-axis is the negative base-10 logarithm of the individual q-value. Use **Volcano plot (PNG)** to save the figure.

See the [MaAsLin3 1.2.0 documentation](https://bioconductor.posit.co/packages/3.22/bioc/vignettes/maaslin3/inst/doc/maaslin3_manual.html) for additional model and output details.
