# Constrained Ordination

## Overview

Constrained Ordination uses dbRDA or CCA to model multivariate community structure while jointly showing sample configuration and variable directionality.
It is used to interpret how variables align with major ordination axes.

## Quick Start

1. Choose the primary model variable, any additional variables, and a taxonomic level.
2. Under **Module Settings**, choose an analysis method and, where applicable, a distance metric.
3. Click **Run Ordination** at the bottom of **Display Options**, then review the biplot and statistical results. Click it again after changing the method, distance, or explanatory variables.

## Inputs and Settings

**Advanced Analysis** includes the collapsible **Model Settings**, **Taxa Settings**, and **Explanatory Vectors** sections.

### Primary and Additional Model Variables

- **Primary Explanatory Variable** defines the main constrained-model term, sample color, and primary centroid labels when categorical.
- **Additional explanatory variables** extend the constrained model with continuous environmental measurements or categorical metadata.
- **Conditioning variables** are included through `Condition()` to adjust for nuisance structure without drawing them as fitted vectors.
- **Standardize Continuous Variables** is on by default. It centers and scales continuous model variables before fitting, which is useful when their measurement scales differ.
- The formula preview reports the selected model structure and the number of complete samples before the analysis is run.

### Feature / Taxa Scope

- Selects which taxa/features are included in ordination context.
- Too many features can make vectors and labels unreadable.

### Taxonomic Level

- Sets granularity of taxon-level contributors.
- Lower rank increases detail and noise; higher rank improves stability.

### Analysis Method

- `dbRDA (capscale)` is distance-based constrained ordination and uses the selected distance metric.
- `CCA` is constrained correspondence analysis and does not use the distance metric input.
- Choose one method and keep it fixed when comparing plots across groups.

### Distance Metric

- Applies only when `dbRDA (capscale)` is selected.
- `Bray-Curtis` is commonly used for relative abundance dissimilarity.
- `Jaccard` compares presence/absence composition after equal-depth rarefaction.
- `Jensen-Shannon` compares relative-abundance probability profiles.
- `Aitchison` is based on log-ratio geometry and can be more robust for compositional structure.

### Automatic Transformation and Filtering

- Transformation is selected automatically according to the analysis method and distance:
  - `CCA`: TSS transformation (relative abundance).
  - `dbRDA + Bray-Curtis`: TSS transformation followed by Bray-Curtis distance.
  - `dbRDA + Jaccard`: rarefaction to the minimum selected-sample depth before taxonomic aggregation, followed by presence/absence transformation and Jaccard distance.
  - `dbRDA + Jensen-Shannon`: TSS transformation followed by Jensen-Shannon distance.
  - `dbRDA + Aitchison`: CLR transformation using `log(count + 1)`, centered within each sample, followed by Euclidean distance.
- After prevalence filtering, **Max Taxa** retains up to the specified number of taxa with the highest total counts before transformation. The default is 100.
- Taxa with zero or non-finite variance after transformation are removed.
- The selected transformation is reported in the Model Summary panel and figure legend.
- These method-specific transformations are fixed to prevent unsupported combinations and ensure reproducible analysis settings.

### Statistical Testing

- The constrained ordination model is evaluated using `vegan::anova.cca`.
- Marginal permutation tests report each explanatory variable after accounting for the other selected variables.
- `vegan::vif.cca` values are displayed to help identify collinearity among model terms.
- Permutation-based tests use 999 permutations, with the random-number generator initialized using seed 42.

## Display Options

### Explanatory Vectors and Taxa Scores

- **Taxa Scores** adds arrows from the fitted constrained ordination. **Top Taxa Scores** defaults to 15. Choose **Selected Taxa (Optional)** to replace the automatic selection with specific taxa. This changes the arrows displayed. **Max Taxa** controls which taxa enter the model. Individual taxon p-values are unavailable.
- **Explanatory Vectors** draws green dashed arrows for continuous explanatory variables.
- **p-values in Labels** adds marginal permutation p-values to explanatory vector labels. Use **Explanatory Vectors to Display** to choose variables. **Only Significant Variables** applies the **p-value Cutoff** (default 0.05). **Maximum Vectors** defaults to 10.
- Categorical variables are represented by centroid labels instead of directional arrows.
- Dense vector display can obscure sample pattern.
- Use filtered vectors for presentation-focused views.

### Label Controls

- **Sample Names** labels individual samples.
- **Sample-to-Centroid Lines** connects each sample to its primary categorical group centroid. Use **Primary-Group Centroids** and **Additional Categorical Centroids** to display the centers of the corresponding groups.
- Useful for balancing readability vs detail.

### Scaling / Display Options

- Adjusts visual emphasis between sample distances and variable vectors.
- **Marginal Density** displays sample distributions along the axes for a categorical primary variable.
- **Group Ellipses** shows group spread. **Group Hulls** draws the convex boundary around each group.
- Keep scaling consistent when comparing multiple biplots.

### Plot Width / Height / Base Font Size

- The base font defaults to 14 pt. **Dot Size** defaults to 5 and ranges from 0.5 to 10. **Dot Outline** adds a dark border to each sample marker.
- **Plot Width (px)** and **Plot Height (px)** default to 700 and 500. Increase them to make room for dense labels and group overlays.
- **Within-Subject Lines** draws a line for subjects with exactly two plotted samples. Choose the metadata column under **Subject ID Variable**.

## Results and Exports

Use **Plot (PNG)** to save the biplot and **Scores (TSV)** to export the ordination scores.

### Sample points

- Relative distance suggests similarity under displayed ordination structure.
- Apparent clusters should be validated statistically elsewhere.

### Arrows (variables)

- Direction: increasing gradient of the variable in ordination space.
- Length: relative contribution/association strength in displayed axes.
- Taxa scores and explanatory vectors have different meanings: taxa use fitted feature scores, while explanatory arrows use continuous-variable biplot scores.

### Angle between arrows

- Small angle: positive co-direction tendency.
- Opposite direction: inverse tendency.
- Near orthogonal: weak directional relation in shown space.

## Presets

### Preset A: Exploratory interpretation

- Moderate feature count
- Show key vectors only
- Minimal label clutter

### Preset B: Presentation figure

- Curated variables with clear biological relevance
- Consistent scaling and larger plot dimensions
- Reduced label density for readability

## Troubleshooting

- Over-interpreting exact distances/angles without considering dimensional reduction limits.
- Displaying too many vectors and losing interpretability.
- Comparing biplots across different scaling/settings without documentation.

## Reporting Checklist

- Grouping variable and selected feature scope
- Taxonomic level
- Analysis method, distance metric, and automatically selected transformation
- Prevalence cutoff, maximum taxa, and permutation settings
- Vector/label/scaling settings
- Main directional patterns and biological interpretation
- Any complementary statistical validation used
