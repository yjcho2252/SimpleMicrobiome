# Random Forest

## Overview

Builds predictive models from microbiome features for:
- **Classification** (categorical outcome)
- **Regression** (continuous outcome)

Main outputs include:
- Model status/summary
- Performance metrics (classification or regression)
- SHAP importance views
- Permutation importance views

Current result tabs:
- `RF Table`: permutation importance table.
- `RF Bar plot`: bar plot of permutation importance.
- `ROC / AUC`: ROC curves and AUC values for classification models when available.
- `SHAP Table`: mean absolute SHAP summary table.
- `SHAP Bar plot`: SHAP importance bar plot.
- `Result`: model status and detailed result text.

## Quick Start

1. Choose an outcome and a taxonomic level.
2. Set the outcome type, feature options, and validation mode.
3. Click **Run Random Forest** and review performance metrics and feature importance.

## Inputs and Settings

### Primary Explanatory Variable

- Defines the main metadata context for filtering and subgroup workflow.
- Use a biologically meaningful grouping column.

### Select subgroup of primary explanatory variable

- Enables nested analysis mode.
- When enabled, model is trained on a restricted subset (primary level + secondary grouping context).

### Primary explanatory level to include

- Active only when subgroup mode is on.
- Restricts samples to one level before modeling.
- Too narrow subset can cause unstable metrics.

### Secondary Variable

- Often used as target context in subgroup scenarios.
- Check class distribution before training.

### Outcome type

- `Auto`: inferred from target format.
- `Classification`: force class prediction.
- `Regression`: force continuous-value prediction.
- Recommendation: set explicitly unless outcome type is unambiguous.

### Levels to include (optional)

- Restricts included outcome classes.
- Useful for focused binary tasks (e.g., Control vs Case).
- Excluding classes changes scientific scope.

### Taxonomic level

- Controls feature granularity (`ASV`, `Genus`, `Species`, etc. depending on data/module state).
- Lower rank increases dimensionality/sparsity.
- `Genus` is often a stable default for first-pass modeling.

### Feature transform

- `TSS`: relative abundance style; intuitive baseline.
- `CLR`: compositional-aware transform; often preferred for robust inference.
- `Presence/Absence`: uses occurrence signal only.
- `log`: compresses extreme abundance and reduces skew.
- Recommendation: compare at least `TSS` and `CLR` for sensitivity.

### Feature prevalence cutoff (0-20%)

- Removes sparse features before model fitting.
- Higher cutoff reduces noise and runtime.
- Too high can remove biologically useful rare taxa.

### Train ratio

- Used in holdout mode.
- Higher value gives more training data but less reliable test estimate.
- Default: 0.8. A typical operating range is 0.75–0.85.

### Top N features by mean abundance

- Default: 100 features.
- Preselects candidate feature space.
- Lower N reduces runtime and overfitting risk.
- Too small N may miss predictive taxa.

### Number of trees (ntree)

- More trees typically stabilize model estimates.
- Runtime increases with ntree.
- Default: 500 trees.

### mtry (0 = auto)

- Number of features considered per split.
- `0` uses module default heuristic.
- Manual tuning can improve performance when feature dimension is high.

### Validation mode

- `Holdout split`: faster, single-split estimate.
- `K-fold CV`: slower, more stable estimate of generalization.

### K for K-fold CV

- Larger K can improve estimate stability but increases runtime.
- Default: 5 folds.

### Random seed

- Default: 1234.
- Ensures reproducibility of splits and model randomness.
- Keep fixed for fair parameter comparisons.

## Display Options

### SHAP target class

- Classification only.
- Chooses which class-specific SHAP explanation is shown.
- Important: SHAP ranking can differ by target class.

### Plot Width / Height / Base Font Size

- Expand **Plot Size** under **Display Options** to adjust **Plot Width (px)** and **Plot Height (px)**.
- Defaults: 1160 × 500 px and a base font size of 11.
- Controls readability of SHAP/importance figures and labels.

## Results and Exports

Under **Download**, choose **RF table (TSV)** for feature importance or **RF bar plot (PNG)** for its visualization. **ROC plot (PNG)** is available for classification results with an ROC curve. When SHAP results are available, use **SHAP summary (TSV)** for feature summaries or **SHAP bar plot (PNG)** for the figure.

### Validation and Metrics Interpretation

#### Classification metrics (typical)

- **Accuracy**: overall correct classification rate.
- **Macro-F1**: mean F1 score across classes.
- **AUC/ROC** (if available): discrimination quality across thresholds.
- **Confusion pattern**: identifies which classes are commonly confused.

Interpretation notes:
- High accuracy with imbalanced classes can be misleading.
- Always inspect class-level behavior, not only one aggregate metric.

#### Regression metrics (typical)

- **R²**: explained variance proportion.
- **RMSE/MAE**: prediction error magnitude.

Interpretation notes:
- Compare errors to practical/biological scale of target variable.
- R² alone is not enough when target range is narrow.

#### Holdout vs K-fold

- Holdout may vary substantially by split.
- K-fold is preferred when sample size is limited or class balance is fragile.

### SHAP Interpretation Guide

#### What SHAP shows

- Feature contribution magnitude and direction for model predictions.
- Helps explain model behavior, not causality.

#### SHAP target class (classification)

- SHAP values are class-conditional in multi-class settings.
- Always report which class SHAP is based on.

#### Reading SHAP bar importance

- Higher absolute SHAP importance = stronger average model contribution.
- Use as ranking signal, then cross-check biological plausibility.

#### Common SHAP pitfalls

- Treating SHAP ranking as causal effect ranking.
- Over-interpreting very small differences among top features.
- Ignoring class-conditional differences.

### Permutation Importance Interpretation

#### What it measures

- Performance drop when a feature is permuted.
- Larger drop indicates stronger predictive dependency.

#### Practical use

- Compare with SHAP top features.
- Stable overlap between SHAP and permutation importance increases confidence.

#### Pitfalls

- Correlated features can dilute individual permutation importance.
- Low importance does not always mean biological irrelevance.

## Presets

### Preset A: Fast baseline

- Tax level: `Genus`
- Transform: `TSS`
- Prevalence cutoff: `5%`
- Top N: `100`
- ntree: `500`
- Validation: `Holdout`, train ratio `0.8`
- Seed fixed

### Preset B: Robust report run

- Run both `TSS` and `CLR`
- Validation: `K-fold CV` (K=5)
- Keep seed fixed
- Compare metric consistency + SHAP overlap

### Preset C: Sparse data stabilization

- Increase prevalence cutoff moderately
- Reduce Top N feature space
- Use K-fold for more stable estimate

## Troubleshooting

- **Overfitting (train high, test low)**:
  - Reduce feature space (Top N), increase prevalence cutoff, use CV.
- **Unstable runs across repeats**:
  - Fix seed, move from holdout to K-fold.
- **Poor minority-class behavior**:
  - Restrict levels for focused comparison or rebalance design.
- **Slow runtime**:
  - Lower Top N, reduce ntree moderately, simplify subgroup filters.

## Reporting Checklist

Include:
- Outcome type and included levels
- Transform method and taxonomic level
- Prevalence cutoff and Top N features
- Validation mode and seed
- Key metrics (with class context if classification)
- SHAP target class and top feature summary
