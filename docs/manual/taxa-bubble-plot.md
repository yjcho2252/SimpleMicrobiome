# Taxa Bubble Plot

## Overview

Taxa Bubble Plot compares how often taxa are detected and how abundant they are across groups.

## Quick Start

1. Choose a **Primary Variable**, optionally choose a **Secondary Variable**, and select a taxonomic level.
2. Under **Module Settings**, set **Top Taxa by Mean Relative Abundance**.
3. Check the size and color legends, then export the plot or summary as needed.

The results update automatically when the analysis settings change.

## Inputs and Settings

- **Primary Variable** defines the X-axis groups when used alone. If you select a **Secondary Variable**, the primary levels define the panels and the secondary levels appear on the X-axis.

- **Taxonomic Level**. Choose **ASV** or an available rank. The initial selection is **Genus** when available and **ASV** otherwise.
- **Top Taxa by Mean Relative Abundance**. Controls how many taxa are included. The default is 20.

## Display Options

- **Bubble Size** and **Bubble Color** control what each visual feature represents. Size represents prevalence by default. The default color palette is **Blues**, with **Auto** color mapping. Choose **Fixed color** to give all bubbles the same color.
- Edit **Plot Width (px)** and **Plot Height (px)** directly. Changing the grouping, taxonomic level, or number of taxa restores the automatically calculated dimensions.
- Choose **Fixed** under **Bubble Size** to set one **Fixed Bubble Size** for all points. For **Prevalence** or **Mean Relative Abundance**, **Maximum Bubble Size** sets the upper end of the size scale. Both controls default to 7.
- **Bubble Outline** adds a border to each bubble. **Hide Vertical Grid Lines** removes the vertical guides. Both options start off. **Base Font Size** defaults to 12.
- Use **X label angle** to choose **0°**, **45°**, or **90°**.

## Results and Exports

- Prevalence is the percentage of samples in a group in which the taxon was detected. Mean relative abundance summarizes the taxon's share of reads across samples in that group. Read both legends when comparing groups.
- Use **Plot (PNG)** to save the figure and **Summary (TSV)** to export the underlying group summaries.
