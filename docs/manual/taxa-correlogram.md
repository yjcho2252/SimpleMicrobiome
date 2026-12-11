# Taxa Correlogram

## Overview

Taxa Correlogram visualizes pairwise correlations between taxa across samples.

## Quick Start

1. Analyze all samples or choose a subset.
2. Under **Module Settings**, choose a taxonomic level and an association mode.
3. Read the matrix using the color and size legends, then export it as needed.

The results update automatically when the analysis settings change.

## Inputs and Settings

- **Primary Variable** and **Group Level to Include** select a subset of samples.
- **Taxonomic Level**. Choose **ASV** or an available rank. The initial selection is **Genus** when available and **ASV** otherwise.
- **Prevalence Filter (%)** and **Max Taxa** limit the matrix. Eligible taxa are ranked by mean relative abundance. The defaults are 10% and 20 taxa.
- Choose abundance-based or presence/absence association. For abundance, select CLR or TSS and Pearson or Spearman correlation. Presence/absence uses phi correlation.

## Display Options

- **Mask Non-Significant Pairs (FDR)** hides pairs above the selected **FDR Cutoff (q)**. Masking and **Significance Marks (\*)** are off by default, and the q cutoff is 0.05.
- **Cluster Taxa** is on by default. The default palette is blue–red, the maximum circle size is 8, and the base font size is 11.
- Edit **Plot Width (px)** and **Plot Height (px)** directly. The app calculates the dimensions from the number of taxa. Changing the analysis settings or taxa selection restores the calculated dimensions.
- Use **X label angle** to choose **0°**, **45°**, or **90°**.

## Results and Exports

- Circle color indicates the sign of each correlation, and circle size indicates its magnitude. Interpret the correlation as an association across samples.
- Use **Plot (PNG)** to save the figure and **Matrix (TSV)** to export the pairwise results.
