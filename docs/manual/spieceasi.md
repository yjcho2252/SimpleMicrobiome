# SPIEC-EASI

## Overview

SPIEC-EASI infers sparse microbial association networks using graphical-model approaches.
This module uses NetCoMi with `measure = "spieceasi"` to estimate taxon association networks.

Compared with SparCC, SPIEC-EASI focuses on sparse conditional-dependency structure rather than correlation-like association alone.

The module supports:
- `Single network`: estimate one or more group-specific networks.
- `Compare two groups`: estimate two group-specific networks and compare their edges.

## Quick Start

1. Choose a grouping variable, levels, and taxonomic level.
2. Choose the analysis mode. Select two groups for a comparison.
3. Click **Run SPIEC-EASI** and review the network or comparison results.

## Inputs and Settings

### Primary Variable

- Defines the metadata variable used for grouping samples.
- If subgroup mode is off, selected levels from this variable determine which group networks are estimated.

### Select subgroup / primary level to include

- Restricts samples to a selected primary level before network inference.
- When subgroup mode is enabled, **Secondary Variable** defines the groups for network estimation.

### Group levels

- Selects the group levels included in the run.
- In `Single network` mode, one or more levels can be selected.
- In `Compare two groups` mode, exactly two levels must be selected.

### Analysis mode

- `Single network`: estimates networks for the selected eligible group levels.
- `Compare two groups`: estimates one SPIEC-EASI network per selected group, then compares shared and group-specific edges.
- Compare mode is descriptive. It does not run a separate edge-level statistical test between groups.

### Taxonomic level

- Options: `ASV`, `Genus`, `Species`, `Strain`.
- Lower levels give more specific but sparser networks.
- Higher levels usually produce more stable and readable networks.

### Prevalence filter

- Default: `10%`.
- Taxa below the selected prevalence threshold are removed before network inference.
- Stronger filtering can improve convergence and runtime but may remove rare taxa.

### Max taxa for network

- Limits the number of taxa entering network estimation.
- Lower values reduce runtime and graph complexity.

### Seed

- Sets the random seed used before network estimation for reproducibility.

## Display Options

### Node size and node color

- Node size options: `Connectivity`, `Abundance`.
- Node color is currently fixed to `None` in the UI.
- These options affect visualization, not the estimated graph.

### Minimum absolute edge weight

- Default: `0.1`.
- Edges are shown in plots/tables only when `abs(weight) >= threshold`.
- This is an effect-size threshold for displayed edges, not a p-value threshold.

Expand **Plot Size** to set **Plot Width (px)** and **Plot Height (px)**. The default is 800 × 550 px. Increase the width if labels overlap in a network with many taxa.

## Results and Exports

Use **Plot (PNG)** on **All**, **Connected**, or **Comparison Network** to save that view. Use **Table (TSV)** on **Table** for the filtered edges, **Differential Edges** for the two-group comparison, or **Hub Table** for hub statistics. Record the **Minimum Absolute Edge Weight** with the export so you can reproduce the displayed network.

### All

- Shows all nodes from the estimated network after edge filtering.
- Isolated nodes may remain visible.

### Connected

- Shows the connected-node view after edge filtering.
- Isolated nodes are excluded.

### Table

- Lists filtered edges from all estimated group networks.
- Edge weight sign indicates positive or negative association.
- The table can be downloaded as a TSV file.
- Numeric values in result tables are displayed to two decimal places.

### Summary

- Reports sample count, taxa count, group variable, nodes, edges, and connected components for each estimated group network.

### Comparison Network

- Available when `Analysis mode = Compare two groups`.
- Visualizes edges classified as `Shared`, `Only <group 1>`, or `Only <group 2>`.

### Differential Edges

- Available in compare mode.
- Reports edge-level differences between the two estimated networks:
  - edge endpoints
  - status (`Shared`, `Only group 1`, `Only group 2`)
  - group-specific weights
  - weight delta
- The table can be downloaded as a TSV file.

### Comparison Summary

- Summarizes node/edge counts, shared edges, unique edges, hub taxa, and modularity for the two groups.

### Hub Table

- Lists hub candidates based on centrality-derived hub scores.
- The hub score combines standardized degree, betweenness, and eigenvector centrality.
- The table can be downloaded as a TSV file.

### Interpretation Guide

#### Edge meaning

- Edges represent sparse conditional-dependency structure under the SPIEC-EASI model.
- This is stronger than simple correlation but still not causal proof.

#### Graph sparsity

- Very dense graphs can indicate weak regularization or overfitting.
- Very sparse graphs can indicate over-filtering, insufficient sample size, or strong regularization.

#### Compare mode

- Compare mode compares two independently estimated group networks.
- `Only group` edges are edges retained in one group network but not the other after the current edge threshold.
- `weight delta` is descriptive and should not be interpreted as a formal differential-network p-value.

## Troubleshooting

- Treating one parameter setting as final truth without sensitivity checks.
- Comparing graphs across runs with different filtering or edge thresholds.
- Over-interpreting weak or unstable edges.
- Ignoring small group sample sizes. Groups with fewer than three samples are skipped.

## Reporting Checklist

- Group/subgroup selection and included levels
- Analysis mode
- Taxonomic level
- Prevalence filter
- Max taxa for network
- Minimum absolute edge weight
- Number of samples, nodes, and edges by group
- For compare mode: shared edges, group-specific edges, and threshold used
