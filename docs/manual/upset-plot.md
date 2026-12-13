# Core & Indicator Taxa

## Overview

**Core Taxa** shows which taxa meet detection and prevalence thresholds in each group. **Indicator Taxa (IndVal)** tests which taxa characterize a group or group combination.

## Quick Start

1. Choose the **Grouping Variable** and **Groups to Include**.
2. Under **Module Settings**, choose **Core Taxa** or **Indicator Taxa (IndVal)**, then set the taxonomic level and thresholds.
3. Select a pattern in the plot to review its taxa in the Results Table.

The results update automatically when the analysis settings change.

## Inputs and Settings

- **Grouping Variable** and **Groups to Include**. Choose 2 to 12 groups. After a data load, the app keeps a valid grouping variable or selects the first available metadata column other than sample ID. It selects all levels automatically when there are at most 12.
- **Taxonomic Level**. Choose **ASV** or an available rank. The initial selection is **Genus** when available and **ASV** otherwise.
- In **Core Taxa**, a taxon belongs to a group if it is detected in at least one sample and meets the group prevalence threshold. **Minimum Group Prevalence (%)** defaults to 50 and **Minimum Relative Abundance (%)** to 0.01.
- In **Indicator Taxa (IndVal)**, set **Maximum Groups per Pattern** to 1 for individual groups, 2 to include pairs, or 3 (default) to include triples. Include at least one more group than the maximum pattern size so each pattern has a comparison group.

## Display Options

- **Groups per Pattern** and **Groups in Pattern** filter the displayed patterns. **Patterns to Show** offers **Top 15**, **Top 25**, or **All**. The default is **Top 25**.
- Edit **Plot Width (px)** and **Plot Height (px)** directly. Changing the analysis mode or pattern filters restores the calculated dimensions. The base font size is 11.

## Results and Exports

### Core Taxa UpSet

- Filled dots identify the groups in each intersection. The top bar counts taxa belonging to exactly those groups, and the side bars give the total number of included taxa in each group.
- The Results Table includes all matching intersections, including those outside the plot limit. Select a plot column to show its taxa. Group prevalence and mean relative abundance (%) use all samples in the corresponding group.
- Use **Core PNG** to save the figure and **Core TSV** to export the current Results Table, including any active pattern selection.

### Indicator Taxa by Group Pattern

**Maximum BH-adjusted q-value** defaults to 0.05. The plot and table include taxa with a Benjamini–Hochberg adjusted q-value at or below this threshold.

- Click a plot column to view its taxa in the Results Table. Click it again to clear the selection.
- Use **IndVal PNG** to save the figure and **IndVal TSV** to export the current Results Table.
