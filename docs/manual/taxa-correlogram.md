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
- For abundance, choose CLR or TSS under **Data Transform** and Pearson or Spearman under **Correlation Method**. Presence/absence uses phi correlation.
- Use **Selected Taxa (Optional)** to focus on a subset of the eligible taxa. Clear the selection to show the full eligible matrix.

## Display Options

- **Mask Non-Significant Pairs (FDR)** hides pairs above the selected **FDR Cutoff (q)**. Masking and **Significance Marks (\*)** are off by default, and the q cutoff is 0.05.
- **Cluster Taxa** is on by default. It orders the selected taxa by average linkage using one minus the correlation as the distance. **Color Palette** defaults to blue–red, **Maximum Circle Size** to 8, and **Base Font Size** to 11.
- Edit **Plot Width (px)** and **Plot Height (px)** directly. The app calculates the dimensions from the number of taxa. Changing the analysis settings or taxa selection restores the calculated dimensions.
- Use **X label angle** to choose **0°**, **45°**, or **90°**.

## Results and Exports

- Circle color indicates the sign of each correlation, and circle size indicates its magnitude. Interpret the correlation as an association across samples.
- **Plot (PNG)** saves the figure. **Matrix (TSV)** exports the correlation matrix in the plotted taxon order. Masking hides circles in the figure and preserves the coefficients in the file.
