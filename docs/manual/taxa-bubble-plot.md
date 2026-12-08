# Taxa Bubble Plot Manual

Use Taxa Bubble Plot to compare how often taxa are detected and how abundant they are across groups.

1. Choose a grouping variable. Choose **ASV** or an available taxonomic rank. The initial selection is **Genus** when available and **ASV** otherwise.
2. Set **Top Taxa by Mean Relative Abundance** to control how many taxa are included.
3. Under **Display Options**, choose what bubble size and color represent. Read both legends when comparing groups. Prevalence is the percentage of samples in a group in which the taxon was detected. Mean relative abundance summarizes the taxon's share of reads across samples in the group.

Edit **Plot Width (px)** and **Plot Height (px)** directly under **Display Options**. Changing the grouping, taxonomic level, or number of taxa restores the automatically calculated dimensions.

Use **Plot (PNG)** to save the figure and **Summary (TSV)** to export the underlying group summaries.

By default, the plot shows the top 20 taxa, with bubble size representing prevalence and the **Blues** palette using **Auto** color mapping. Choose **Fixed color** to give all bubbles the same color.
