# Beta Diversity

## Overview

Beta Diversity evaluates **between-sample dissimilarity** and visualizes sample structure in reduced dimensions (ordination).
It is used to assess whether groups differ in community composition.

## Quick Start

1. Choose an analysis method, distance, and taxonomic level in **Module Settings**.
2. Choose grouping variables for the plot.
3. Inspect the plot and open the relevant statistical or exploratory analysis section.

The plot updates automatically. Clustering, EnvFit, and BIOENV have their own run controls.

## Dissimilarity

Select **Analysis Method → Dissimilarity** to see one point per eligible sample in each comparison. **Display** defaults to **Within & Between**. Choose **Within only** or **Between only** to focus on one type of comparison. All panels share a vertical scale.

- **Within-group** boxes use the primary group colors. Each point shows the sample's mean distance to all other eligible samples in its group, excluding itself.
- **Between-group** boxes are gray. Each sample contributes its mean distance to eligible samples in the opposite group. For groups A, B and C with five samples each, each within-group box contains five points and each between-group box contains ten. A sample in A contributes separate means to A vs B and A vs C.

With a secondary variable, each row includes only pairs from the same secondary level. Set **Dot Size** to zero for automatic sizing or enter a positive size to override it.

For technical replicates, enable **Advanced Analysis → PERMANOVA → Within-Subject Pairing** and select the original sample ID under **Subject ID Variable**. Choose **Within only** when replicates share a group. Each replicate contributes one point. Two matched replicates have identical means. Samples without an eligible partner are omitted. For longitudinal data, select the subject ID and use time as the primary variable to compare visits with **Between only**.

Sample means can share distances and are not independent observations. PERMANOVA and PERMDISP use the original distance matrix independently of the display filter. Paired PERMANOVA requires subjects spanning multiple levels of the tested variable.

## Inputs and Settings

### Distance Method

The distance choice is the most important modeling decision in this module.

#### Bray-Curtis

- **What it captures**: abundance-based compositional difference.
- **Sensitive to**: medium/high abundance taxa.
- **Less sensitive to**: shared absences.
- **Use when**: abundance shifts are biologically central.

#### Jaccard

- **What it captures**: presence/absence turnover.
- Samples are automatically rarefied to the lowest selected read count before conversion to presence/absence. The applied depth appears below the plot.
- **Ignores**: abundance magnitude.
- **Use when**: detection pattern matters more than abundance scale.

#### Jensen-Shannon

- **What it captures**: divergence between relative abundance distributions.
- **Sensitive to**: global distribution-shape differences across taxa.
- **Use when**: profile-level compositional pattern differences are the main focus.

#### Aitchison (CLR log(x+1) pseudocount)

- **What it captures**: log-ratio geometry for compositional data.
- **Requires/assumes**: CLR-type compositional treatment.
- **Use when**: compositional interpretation is prioritized.

### Primary Variable (Color)

- **What it controls**: Main group color mapping and interpretation axis.
- Only categorical metadata variables with at least two observed levels are available.
- The primary group palette applies to PCoA and NMDS. Individual group colors can be customized.
- **Effect of setting**:
  - Defines the primary visual separation narrative.
  - Too many levels reduce readability.
- **Current behavior**: The first available categorical metadata variable is selected by default.

### Secondary Variable (Shape)

- **What it controls**: Shape encoding for subgroup context.
- Only categorical metadata variables are available; continuous metadata remain available in EnvFit and sample color overlays.
- **Effect of setting**:
  - Adds another layer of interpretation without forcing facets.
  - Too many shape levels can become visually noisy.

### Within-Subject Pairing

- **What it controls**: Enables repeated-measures handling for PERMANOVA when the metadata contain a subject-level identifier.
- **Required input**: A `Subject ID Variable` that identifies the paired samples across the grouping axis.
- **Current behavior**:
  - When the selected subject ID has repeated measurements across the grouping axis, PERMANOVA is run with `vegan::adonis2()`.
  - The subject ID is used as the blocking variable so permutations are restricted within subject.
  - The results box shows both the calculation tool and the pairing status.
  - When pairing is enabled but the data are not ready, the results box shows a pairing-not-ready message instead of implying paired inference.

### Taxonomic Level

- **Options**: `ASV`, `Species`, `Genus`.
- **Effect of setting**:
  - `ASV`: highest resolution, often noisier/sparser.
  - `Genus`: more stable, often easier to interpret group trends.

## Display Options

- **Preset** appears beside **Color Palette**. Choose **Default** to restore the initial display settings, including the Set2 palette, automatic axis limits, and default group colors.
- **Preset-1** sets **Base Font Size** to 16 and **Dot Size** to 1, turns off **Dot Outline**, and enables **Centroids**, **Sample-to-Centroid Lines**, **Group Hulls**, and **Marginal Density**. Other display settings keep their current values.
- **Custom** appears as the selection when you edit a setting controlled by the active preset. You can then reapply either preset.
- **Plot Width (px)** and **Plot Height (px)** default to 700 and 500. The initial base font is 14 pt and the dot size is 5.
- **Dot Size** ranges from 0.5 to 10. Larger points improve visibility but can hide overlap.
- Expand **Plot Overlays & Annotations** to configure point outlines, group shapes, labels, and connecting lines. **Dot Outline** helps distinguish overlapping points.
- Turn on **Marginal Density** to show distributions along both axes. **Density Group** defaults to **Primary**. Select **Secondary** to group the curves by the shape variable. If that variable is unavailable, the plot uses the primary groups.
- **Centroids** displays group names at their centers.
- In **Sample Color Overlay**, set **Color by** to **Alpha Diversity** and choose an **Alpha Metric** (Shannon, Observed, Chao1, or Simpson), or choose **Taxon Relative Abundance** and select a taxon. Set **Color by** to **None** to make **Overlay Cluster Colors on Dots** available.
- **Group Ellipses** shows each group's spread around its center.
- **Group Hulls** draws a convex hull (`chull`) polygon per group in ordination space.
  - Hulls require at least 3 samples per group.
  - Hulls are useful for quick group footprint comparison, but are sensitive to outliers.
- **Sample Names** labels individual samples.
- **Within-Subject Lines** draws a line for subjects with exactly two plotted samples. Choose the metadata column under **Subject ID Variable**. This display option works independently of PERMANOVA pairing.

### Axis Limits

Set **X-Axis Min**, **X-Axis Max**, **Y-Axis Min**, and **Y-Axis Max** to use the same scale across figures. Leave the limits blank for automatic scaling.

## Results and Exports

### Ordination

- **Module Settings** contains the analysis method, distance metric, and taxonomic level.
- **Advanced Analysis** contains PERMANOVA, PERMDISP, EnvFit, BIOENV, and Clustering.
- Use **Analysis Method** to switch between PCoA (the default), NMDS, and Dissimilarity.
- Use **Plot (PNG)** at the bottom of the left panel to download the selected plot.
- Selecting NMDS runs the ordination. Use **Re-run NMDS** below the plot to run it again. **NMDS Run Details** appears when an NMDS plot and its run details are available.
- **Clustering Results**, **EnvFit Results**, and **BIOENV Results** appear independently after you click their respective Run buttons.

### PERMANOVA and PERMDISP

PERMANOVA is the main hypothesis test shown in the results box.

Enable **Run pairwise comparisons** under **PERMANOVA** to compare unpaired groups when at least three eligible groups are available. The table appears in the PERMANOVA results box and reports Holm-adjusted p-values.

- **Adjust for covariates** fits a model for independent samples. The results compare adjusted and unadjusted group effects using the same complete samples and permutations.
- **PERMDISP** compares within-group dispersion using the same distance metric and grouping variable. With **Show PERMDISP Results** enabled, select **Run pairwise comparisons** to see permutation p-values and Holm-adjusted p-values for three or more unpaired groups. With two groups, the overall test already compares that pair. PERMDISP uses no covariate adjustment. In pairing mode, only the dispersion plot is shown.
- **Tool used**: `vegan::adonis2()`
- **Display fields**:
  - Grouping variable
  - Distance metric
  - Pairing status
  - R-squared
  - P-value
- **Paired data behavior**:
  - If `Within-Subject Pairing` is enabled and a valid subject ID variable is available, the app treats that subject as a blocking factor.
  - This keeps the test aligned with repeated-measures structure rather than independent-sample permutations.
  - If pairing is enabled but not ready, the UI explicitly says so instead of implying paired inference.

### Clustering

Used to segment samples in ordination-derived space.

#### Clustering mode

- `Manual k`: you set the number of clusters directly.
- `Auto k (Silhouette)`: module searches a range and picks k by silhouette quality.

#### Manual k

- Best when you have hypothesis-driven expected cluster count.
- Risk: forcing k can produce biologically weak partitions.

#### Auto k min / max

- **Auto k Min** and **Auto k Max** set the requested range of candidate cluster counts. The defaults are 2 and 10.
- Too narrow range can miss better solutions.
- Very wide range can increase runtime and unstable small-cluster solutions.

#### Show cluster labels on plot

- Adds cluster IDs to ordination view.
- Helpful for communication and downstream cluster-specific review.

#### Overlay cluster colors on dots

- Overlays clustering-result colors directly on ordination dots.
- Adds a `Cluster` legend category for visual cluster membership tracing.
- Useful for checking how algorithmic clusters align with metadata-colored structure.

#### Run Clustering and reuse assignments

1. Click **Run Clustering** with the current settings. In **Auto k (Silhouette)** mode, the results include a plot of mean silhouette width by k with the selected k highlighted.
2. Click **Add Clusters Metadata** to make the `PAM_Cluster` column available in the session's metadata selectors. Confirm replacement if the column already exists. Samples excluded from clustering have missing assignments.
3. Use **Download Metadata** to export the full sample metadata as a TSV with `SampleID` and the current `PAM_Cluster` assignments. The download is available without applying the assignments to the session.

After **Add Clusters Metadata**, open **Edit Metadata** in [Preprocessing](/manual/preprocessing.html) to review `PAM_Cluster` alongside other sample information. Applying **Reset Metadata** restores the original assignments if the loaded table contained this column, or removes the column if you added it during this session.

#### Interpretation notes for clustering

- Clusters are algorithmic partitions, not automatic biological classes.
- Always compare cluster assignment with known metadata.
- Validate whether cluster structure persists across distance methods.
- `Average silhouette width` is the mean silhouette value across all samples (not a mean of per-cluster means).
- In auto mode, optimal `k` is selected by maximizing average silhouette width.

### EnvFit

Fits metadata/taxa vectors onto ordination to identify directional associations.

#### EnvFit variable selector

- Chooses metadata variables for vector fitting.
- Include only biologically interpretable candidates.

#### EnvFit taxa selector

- Use **Additional Taxa Abundance Variables (Optional)** to include selected taxa alongside metadata variables as EnvFit vectors. A short list keeps the arrows and labels readable.

#### Show only significant vectors

- Displays only vectors passing significance threshold.
- Improves readability and reduces false emphasis.

#### p-value cutoff

- Threshold for vector retention (default commonly 0.05).
- Lower cutoff = stricter, fewer vectors.

#### Overlay EnvFit vectors on plots

- Adds vectors to PCoA/NMDS panels.
- Useful for directionality interpretation, but can over-clutter dense plots.

#### Run EnvFit

- Recomputes vector fitting with current selections.

#### Interpretation notes for EnvFit

- Vector direction indicates association gradient.
- Vector length reflects relative strength in ordination space.
- Significant vectors do not imply causality.

### BIOENV

Open the collapsed **BIOENV** section below **EnvFit** and select up to 10 numeric metadata variables measured independently of the microbial community data. **Maximum Variables per Combination** defaults to 4. Click **Run BIOENV** to compare standardized Euclidean metadata distances with the selected community distance at the current taxonomic level.

BIOENV excludes variables without variation and uses the same complete samples for every combination. It requires at least three complete samples and limits the search to 20 million pair-by-combination comparisons per run. To reduce a large search, select fewer variables, lower the maximum combination size, or analyze fewer samples.

The results show the overall best combination, the best combination for each size, a plot of Spearman rank correlations, and sample inclusion counts. Higher Spearman rho indicates closer agreement between the two distance patterns. **BIOENV TSV** includes the results, candidates, exclusions, and analysis settings. Treat the reported correlations as exploratory.

#### Global BEST permutation test

For independent samples, **Run BIOENV** includes a Global BEST test with a fixed request of 999 permutations. The p-value appears once, below the combination rows in the BIOENV results table, and applies to the entire search. Within-subject pairing runs the exploratory BIOENV search only.

Each permutation shuffles the community sample labels and finds the highest Spearman rho across the same combinations and complete samples used in BIOENV. The global p-value is one plus the number of permuted maxima at least as large as the observed maximum, divided by one plus the number of permutations performed.

The test automatically reduces the number of permutations to fit the 3 billion comparison limit. The number of comparisons is the product of sample pairs, combinations, and permutations. Small sample sets may further limit the number of available permutations. The **Global BEST Permutation Details** section reports the requested and performed counts and the reason for any reduction. It also includes a histogram and a **Global BEST TSV** download with the test results and settings.

## Presets

### Interpretation Examples

#### Scenario A: Separation in Bray, weak in Jaccard

- Suggests abundance magnitude drives group differences more than simple occurrence turnover.

#### Scenario B: Strong clustering but weak metadata alignment

- Algorithmic partition exists, but biological meaning may be limited.

#### Scenario C: EnvFit shows many vectors, most near threshold

- Prioritize robust vectors (lower p-cutoff or repeated confirmation) before strong claims.

### Preset A: Exploratory baseline

- Distance: `Bray-Curtis`
- Primary color variable only
- Ellipses on, hulls optional, sample names off
- No manual axis limits

### Preset B: Cluster-focused

- Clustering mode: `Auto k (Silhouette)`
- k range: moderate (e.g., 2-10)
- Use **Download Metadata** to export cluster assignments

### Preset C: EnvFit-focused

- Select limited metadata + taxa candidates
- `Show only significant vectors` on
- Keep p-cutoff conservative for report figures

## Troubleshooting

- Treating clustering output as definitive biological subgrouping.
- Over-interpreting EnvFit arrows without checking significance and consistency.
- Ignoring method sensitivity (distance choice can change conclusions).
- Interpreting hull area alone as statistical separation; hulls are descriptive overlays, not hypothesis tests.
