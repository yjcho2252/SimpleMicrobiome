# Taxa Bubble Plot Manual

## Overview

Taxa Bubble Plot compares how often taxa are detected and how abundant they are across groups.

## Quick Start

1. Choose a grouping variable and taxonomic level.
2. Set **Top Taxa by Mean Relative Abundance**.
3. Check the size and color legends, then export the plot or summary as needed.

The results update automatically when the analysis settings change.

## Inputs and Settings

- **Taxonomic Level**. Choose **ASV** or an available rank. The initial selection is **Genus** when available and **ASV** otherwise.
- **Top Taxa by Mean Relative Abundance**. Controls how many taxa are included. The default is 20.

## Display Options

- **Bubble Size** and **Bubble Color** control what each visual feature represents. Size represents prevalence by default. The default color palette is **Blues**, with **Auto** color mapping. Choose **Fixed color** to give all bubbles the same color.
- Edit **Plot Width (px)** and **Plot Height (px)** directly. Changing the grouping, taxonomic level, or number of taxa restores the automatically calculated dimensions.

## Results and Exports

- Prevalence is the percentage of samples in a group in which the taxon was detected. Mean relative abundance summarizes the taxon's share of reads across samples in that group. Read both legends when comparing groups.
- Use **Plot (PNG)** to save the figure and **Summary (TSV)** to export the underlying group summaries.
