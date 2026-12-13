# Taxonomic Tree

Open **Taxa Profiles → Taxonomic Tree** to explore the taxonomic hierarchy. Branch lengths represent classification levels rather than evolutionary distances.

## Compare two groups

1. Load the HMP example and choose **Paired bars** under **View**.
2. Select **body_habitat**, set **Oral** as the reference and **Skin** as the comparison, and choose **Genus** for **Tree Depth**.
3. Open **Statistical Testing** to adjust the significance threshold or highlight paths to significant taxa. Use **Top N Taxa** to limit the display by mean relative abundance.

## Use differential abundance results

Run a categorical comparison in ANCOM-BC2, MaAsLin2 or MaAsLin3 first. In the tree, choose that method under **Significance Source** and select a comparison. The tree uses the current run's samples and taxonomic level. For MaAsLin3, choose **Abundance**, **Prevalence** or **Joint**.

Bars show observed means. Marker colors follow the model effect, which can differ from the difference in means. Joint tests have no single direction. Gray open nodes or light gray ring markers identify untested taxa. Highlighted paths connect significant tips without testing their ancestors.

Download the figure as **PNG** or **PDF**, or select **CSV** for the displayed taxa and statistics.
