# Shotgun preview for MetaPhlAn 4, HUMAnN 3 and Meteor2

Start R in the SimpleMicrobiome-Shotgun project root and run `source("run_shotgun.R")`.
The launcher enables the integrated preview for this run. For a development server, set
`SIMPLEMICROBIOME_ENABLE_SHOTGUN=true` before starting Shiny. A normal launch keeps the existing 16S interface.

## Load a single or combined dataset

1. In **Data Loading**, switch from **Amplicon** to **Shotgun Metagenomics**.
2. Keep both profiles checked or clear the one you do not need. Select an analysis
   tool for each checked profile. Use **Load Example** to try that combination.
   **Download Example** saves a ZIP with metadata and the selected tables,
   including any applicable Meteor2 taxonomy or module definitions.
   Extract the ZIP before uploading individual files.
   **Reset All** restarts the session and clears unsaved work.
3. For your own data, upload one metadata file and both checked abundance tables
   (or just one for a single profile). Choose **Validate and load**. All selected
   tables must have exactly the same sample IDs as metadata. Column order may differ.
   A validation error leaves no partially loaded dataset.
4. In **Preprocessing**, edit metadata, select samples and set their order once.
   With both profiles loaded, use **Taxonomic** and **Functional** to switch the
   preview, settings and abundance download. Rank and module settings stay independent.
   Plot-specific zero-total exclusions may lead to different displayed sample counts.

**Taxa Profiles**, **Diversity**, **Association** and **Random Forest**
appear with a taxonomic table. **Differential Abundance**
offers MaAsLin3 for a taxonomic table and Functional MaAsLin3 for a functional table.
**Functional Profiles** appears with a functional table, and **Association** then includes functional views. **Functional Contribution**
requires stratified HUMAnN rows. ANCOM-BC2, MaAsLin2 and network analysis are not part of
shotgun mode. Switching analysis type reloads the app and clears the current workspace.
Save the session or export results first. The address ending in `?mode=shotgun` opens shotgun mode directly.
Changing a shotgun file, tool or profile selection clears the shotgun workspace,
including unsaved edits. Export data before replacing files or reloading the app.

## Save and restore Shotgun input tables

After a successful upload or example load, choose **Save Session** beside
**Data Input**. Choose **Load Session** in Shotgun mode at the same address
in the same browser profile to resume. Each mode has one separate save.
Resetting the app keeps these saves. Clearing site data removes them.

The snapshot contains original input files, optional Meteor2 tables, the functional
hierarchy and tool choices. Loading validates the files again before replacing the current data.
Export edited metadata separately and reapply filters, sample selections and
plot settings after loading. Avoid saving sensitive inputs on shared devices.

Browser storage limits apply. The encoded snapshot must also fit the server
upload limit (100 MiB by default). Base64 encoding adds about one third to
the original file size. A failed save keeps the previous snapshot.

## Explore Meteor2 merged tables

Select **Meteor2** as the analysis source for either profile in **Data Loading**.
Use **Load Example** to try the selected source or provide a wide merged TSV (plain
or XZ-compressed) and metadata starting with `SampleID`. Each abundance column
must match one metadata sample. Use the same catalogue and normalization across samples.
Changing a file, source or table type clears that workspace and its unsaved edits.

### Taxonomic profiles

In **Data Loading → Taxonomic profile**, upload [MSP abundance](../sample/shotgun/demo_msp.tsv)
(`*_msp.tsv`, first column `msp_name`). Optionally include
[MSP taxonomy](../sample/shotgun/demo_msp_taxonomy.tsv) (`*_msp_taxonomy.tsv`).
The join uses MSP IDs, independent of row order. Recognized columns are superkingdom,
phylum, class, order, family, genus and species. Missing labels and unmatched MSPs
contribute to the unclassified share at that rank. Higher ranks group by lineage.

In **Preprocessing**, MSP is the default rank. **Original MSP TSV** preserves
the input units for selected samples. **Abundance TSV** reports percentages of the
sample MSP total at the selected rank. Zero totals have undefined shares. The optional
classified-only rescaling excludes unclassified values. Taxonomic plots, Alpha and
Beta use the selected samples. Diversity uses classified features only.

### Functional profiles

In **Data Loading → Functional profile**, select one of the following merged outputs.

| Abundance file | First column | Interpretation |
| --- | --- | --- |
| `*_modules.tsv` | `mod_id` | Module abundance |
| `*_kegg_as_genes_sum.tsv` or `*_dbcan_as_genes_sum.tsv` | `annotation` | Gene sum |
| `*_kegg_as_msp_sum.tsv` or `*_dbcan_as_msp_sum.tsv` | `annotation` | MSP sum |

For [modules](../sample/shotgun/demo_modules.tsv), add
[definitions](../sample/shotgun/demo_modules_definition.tsv) from `*_modules_definition.tsv`
with id, type and name to display labels and filter by type (e.g. GMM or GBM).
Without definitions the app uses module IDs. With renamed annotation files, verify
the selected method manually because both sum types share the same header.

The functional preview exports original values or shares. Functional Bar Plot,
Functional Bubble Plot and Functional Comparison use each sample's total across
the selected table or module type before display filters. Functions may overlap.
These percentages describe the selected feature sum, not a proportion of organisms.
Gene-level tables, strain trees and BIOM files are outside this preview.

### Why Functional Contribution is limited to HUMAnN

Merged annotation sums do not specify the contributing MSPs. A module completeness
table is also not an abundance table. A separate module attribution analysis would
need the matching MSP abundances, per-sample MSP/module completeness, the run's
completeness threshold and consistent catalogue and filtering settings. Reconstructed
totals would need verification against the module table. The app does not infer these
contributions. See the [Meteor merger](https://github.com/metagenopolis/meteor/blob/218a907df77cd32745439f6db6bf721899cbe514/meteor/merging.py),
[profiler](https://github.com/metagenopolis/meteor/blob/218a907df77cd32745439f6db6bf721899cbe514/meteor/profiler.py)
and [official test tables](https://github.com/metagenopolis/meteor/tree/218a907df77cd32745439f6db6bf721899cbe514/meteor/tests/test_merging/expected_output).
The bundled examples are synthetic. Run `Rscript --vanilla tests/meteor.R` from the project root.

## Explore HUMAnN 3 pathways

1. Select **HUMAnN 3** for **Functional profile**. Clear **Taxonomic profile** to load functions alone. Choose **Load Example** or upload a
   [merged pathway abundance TSV](../sample/shotgun/merged_pathabundance.tsv)
   and [metadata](../sample/shotgun/metadata.tsv). MetaPhlAn is optional.
2. Choose **Continue to Preprocessing**. Edit metadata, filter groups or select rows,
   and set plot order. Selections and edits also apply to any loaded taxonomic profile.
3. Preview and export the original community abundances or switch to pathway shares.
   Export metadata separately to retain edits. The first 10 pathways and 8 samples
   are shown in the preview. Downloads include all selected samples.
4. Open **Functional Bar Plot** for sample profiles or group means, **Functional Bubble Plot**
   for mean share and prevalence, or **Functional Comparison** for group tests using
   percentages or log10(percent + 1).

Start the TSV with `# Pathway` and one column per sample, all in the same unit.
Use unique pathway IDs and finite nonnegative abundances. Metadata must start with
`SampleID` and match all samples. Exact names take priority. The loader also accepts
HUMAnN suffixes such as `_Abundance` and `_Abundance-CPM`.
Only upload abundance tables. Coverage files with renamed headers can look identical
to abundance tables. Gene family tables are unsupported.

Only community rows enter the three pathway plots and preprocessing exports. Species contributions (rows with a pipe)
and special rows such as UNMAPPED and UNINTEGRATED are stored separately in memory.
Plots always divide each value by the sample's community pathway sum and multiply
by 100 before applying display filters. This is a share of reported pathway abundance,
not a fraction of sequencing reads. A zero total gives NA in the percentage preview.
Such samples remain in original exports and are omitted from plots and tests.
In the example, S01 has a 60% share for DEMO-01 and S06 has a zero total.

## Explore functional contributions

Open **Functional Profiles → Functional Contribution** with the same HUMAnN file. This view
requires rows such as `DEMO-01: Carbohydrate metabolism|g__Example.s__Example_A`.
The community views remain available if the file lacks stratified rows.
The functional sample selection, metadata edits and ordering apply here too.

- **Pathway → Species** stacks the top contributors per sample or their group means.
  Others combines the remaining strata after ranking by mean across samples.
- **Species → Pathway** shows separate panels for the selected species. Each
  percentage uses its own pathway denominator. These percentages do not sum to 100
  across pathways.
- **Heatmap** shows sample means overall or by group. Filter either axis and swap
  axes as needed. Top N ranks each axis by the strongest mean pair. Clustering
  uses pooled means, Euclidean distance and average linkage. Grey cells are missing
  or undefined. Missing values count as zero only when ordering the axes.
- **Comparison** shows individual samples and performs pairwise Wilcoxon or t-tests
  within a pathway. Choose a group variable and up to 12 species. In paired mode,
  select a subject ID. The test uses the median per subject and group, matched for
  each pair. Sample counts show valid observations before matching. At least two
  subjects must match, or two samples per group for unpaired tests. The table reports
  skipped tests and adjusts across species and pairs together (BH by default).

For each pathway and sample the percentage denominator is the sum of included
stratified values. With the example, DEMO-01 in S01 has a community estimate of 30.
The four strata sum to 25, so Example_A contributes 10 / 25 = 40%. Excluding
unclassified changes this to 10 / 17. Display filters never change the denominator.
Zero totals give undefined shares. Means and tests omit those values and missing
group labels. Original abundance retains zero observations. Gene content reflects
functional potential and does not measure metabolic activity.

Use **PNG** or **Data TSV** for the current view and **Tests TSV** for comparisons.
Run `Rscript --vanilla tests/contribution.R` to check the four tabs.

## Load a MetaPhlAn profile

1. In **Data Loading**, select **MetaPhlAn 4** for **Taxonomic profile**. Clear **Functional profile** to load taxonomy alone.
2. Choose **Load Example** for six synthetic samples or select your two files and click **Validate and load**.
3. Expand **Loaded profile details** to check the database, sample count, rank counts and unclassified range, then choose **Continue to Preprocessing**.

The [example profile](../sample/shotgun/merged_abundance_table.tsv) and
[example metadata](../sample/shotgun/metadata.tsv) are also available from the loading page.

- Use a tab-separated `.tsv` or `.txt` table from `merge_metaphlan_tables.py` with a `clade_name`
  column and one relative abundance column per sample in percent. Keep the database comment,
  full taxonomic paths and any `UNCLASSIFIED` row. Each rank is read independently.
  The terminal prefix `s__` identifies species and `t__` identifies SGBs.
- Metadata must have a unique `SampleID` in the first column and exactly the same samples as the profile,
  in any order. Use TSV, TXT, CSV or the first worksheet of XLSX or XLS. Store IDs with leading zeros as text.
  If only IDs are supplied, all samples belong to a single group.
- Choosing a replacement file clears the previous Shotgun workspace, including unsaved edits.
  The Amplicon dataset and saved browser session stay separate.

## Prepare and export

Choose a rank, select table rows or use **Include** and **Exclude** for group values.
**Edit Metadata** changes a draft until you choose **Apply Changes**. Use **Order samples by**
to set the column order of the abundance export and row order of the metadata export.
To customize a group order, choose the same field under **Group by** and **Order samples by**,
then expand **Group order** and move the levels.

Original percentages are preserved by default. Missing unclassified information is not inferred.
**Rescale classified taxa to 100%** divides each classified value by the reported classified sum
at the selected rank, multiplies by 100 and omits the unclassified row. A zero sum produces
`NA` for that sample. The preview is limited to 10 rows and 8 samples.
**Abundance TSV** and **Metadata TSV** include the complete selection.

## Plot the selected samples

Use the three plots under **Taxa Profiles**. They share the sample selection, edited metadata, ordering
and rescaling settings from preprocessing. Each plot starts at the preprocessing rank.
Choose another reported rank within a plot to explore it independently.

- **Taxa Bar Plot** shows sample compositions or group means. The Top N and threshold
  settings apply to classified taxa. The reported unclassified share is displayed separately
  from Others. A partially reported profile can sum to less than 100%.
- **Taxa Bubble Plot** summarizes classified taxa by mean percentage and prevalence.
- **Taxa Comparison** compares classified taxa using percentages, log10(percent + 1) or CLR.

Rescaling excludes samples with no classified abundance at the chosen rank. The plot reports
the number excluded. Without rescaling, fully unclassified samples remain in the denominator.
No read-based rarefaction is performed. Use preprocessing for full abundance and metadata exports.

Use **Save Session** to keep the original inputs. Download any edited tables before closing the app.

## Explore diversity

Open **Alpha Diversity** or **Beta Diversity** after selecting samples.
Each view starts at the preprocessing rank and allows a separate rank choice.
Both use only classified taxa at that rank and normalize each sample to a sum of one,
regardless of the percentage display setting. The sample summary reports exclusions
for zero classified abundance. These profiles do not contain read counts.

- Alpha supports Observed (taxa with positive abundance), Shannon (natural log) and
  Simpson (1-D), with group comparisons and paired tests. Chao1 is unavailable.
- Beta supports Bray-Curtis, Jensen-Shannon, Aitchison (Euclidean distance after CLR)
  and binary Jaccard (positive abundance means present). Use PCoA or NMDS to explore distances. For group comparisons,
  select categorical metadata with replicated groups for PERMANOVA and PERMDISP.
  No rarefaction is applied.

In the example, try Species with Bray-Curtis or SGB with Jaccard. Species presence
is identical across the five classified samples, so Species Jaccard distances are
all zero and cannot be ordinated. Genus Bray-Curtis yields a single PCoA axis.

## Explore associations and lineages

Each view starts at the preprocessing rank and allows a separate rank choice.
Changing the rank keeps the sample groups and model variables. Only classified taxa are shown.
Samples with zero classified abundance are excluded and counted above the results.

- **Core & Indicator Taxa** and **Taxonomic Tree** use the percentages selected in
  Preprocessing, so unclassified abundance remains in the denominator unless you rescale.
  The tree can highlight taxa from its own Wilcoxon tests or from the MaAsLin3 results.
- **Constrained Ordination** offers dbRDA with Bray-Curtis, Jaccard, Jensen-Shannon or
  Aitchison distances, and CCA. No rarefaction is applied.
- **Association Heatmap**, **Taxa Correlogram** and **Random Forest** offer relative
  abundance and CLR, among other transformations.

### Centered log-ratio (CLR)

CLR compares each taxon with the geometric mean of all classified taxa at the selected rank.
It does not depend on the unclassified share or on the rescaling setting. Zeros have no logarithm, so each
zero is replaced with half the smallest positive share of classified abundance in the selected samples.
Taxa absent from every selected sample are left out of the reference. Prevalence and maximum taxa filters
are applied afterwards and do not change CLR values. Changing the sample selection can change them.

Results for rare taxa with many zeros depend on this replacement. Compare them with another
transformation before drawing conclusions. The 16S workspace keeps its existing CLR for counts.

### Functions

- **Functional Association Heatmap** compares functions with groups or continuous metadata.
  Set **Column View** to individual samples for a function by sample heatmap.
- **Functional Correlogram** shows correlations between pairs of functions.
- **Function-Taxa Correlation** appears when both profiles are loaded. It correlates each function
  with each taxon across the samples that have both, using Spearman or Pearson correlation. Click a cell to
  see its samples. The FDR adjustment covers all tested pairs.

Group differences alone can produce function-taxa correlations. Select one group level to check whether
a correlation also holds within that group. Both profiles come from the same DNA, so a correlation does not show
that a taxon carries the function. With HUMAnN, compare the result with Functional Contribution.

### Higher functional levels

Add a **Functional hierarchy** file in Data Loading, then choose a **Functional level** in Preprocessing.
The level applies to all functional plots, tests, correlations and exports. Functional Contribution keeps the
original pathways. The app includes no hierarchy database, so supply the one that matches your annotation version.

- Use a tab-separated file with a header row. Put feature IDs first, then one column per level from
  highest to lowest. HUMAnN IDs are the part before the colon. See the
  [example file](../sample/shotgun/demo_function_hierarchy.tsv).
- Two columns with an ID and a lineage such as `Class|Subclass|Type` also work. The header is optional.
- A function listed in several groups is divided equally between them, so each sample still sums to 100%.
- Functions missing from the file are kept as Unassigned. A shorter lineage stays under its last known
  group, marked as unspecified.

## Test differential abundance

### Taxonomic profiles

Open **Differential Abundance → MaAsLin3** after selecting samples in Preprocessing.
The view starts at the preprocessing rank. Changing the rank keeps the model variables.
Each reported rank is tested as is, without summing lower ranks.

- MaAsLin3 fits abundance among detected samples and prevalence of detection.
  Covariates, interactions, random intercepts and the other model options work as in 16S mode.
- The denominator follows Preprocessing. Original percentages keep the unclassified share.
  **Rescale classified taxa to 100%** tests shares of the classified total.
  No further normalization is applied before the log transform. Unclassified itself is not tested.
- The zero threshold is a percentage of the same denominator.
- Samples with zero classified abundance are excluded and counted above the results.
- Profiles contain no read depth, which can affect detection. If your metadata has a
  sequencing depth column, consider adding it under **Additional Covariates**.

### Functional profiles

Open **Differential Abundance → Functional MaAsLin3** for HUMAnN pathways or the loaded
Meteor2 function table. It appears next to the taxonomic view when both profiles are loaded.
Sample selection, metadata edits and ordering are shared. Model settings, multiple testing
correction and results are separate for each view.

- Each function is tested as a share of the sample's total across the selected table.
  With Meteor2 modules, the module type selected in Preprocessing sets both the tested
  modules and the denominator.
- For HUMAnN only community pathway rows are used. Species contributions, UNMAPPED and
  UNINTEGRATED are neither tested nor part of the denominator, so group differences in
  the unmapped share are not reflected in the results.
- Samples with zero functional abundance are excluded and counted above the results.

### Availability

ANCOM-BC2 and MaAsLin2 are not part of shotgun mode. The bundled example has only six samples
and a few taxa per rank, so use it to check the workflow rather than to interpret results.

## Checks

From the project root, run `Rscript --vanilla tests/shotgun_import.R` and
`Rscript --vanilla tests/shotgun_workflow.R`. The second check uses Shiny's
`testServer()` and requires the testthat package. Run `Rscript --vanilla tests/shotgun_plots.R`
for the plot and percentage checks. Run `Rscript --vanilla tests/shotgun_diversity.R`
with the app dependencies installed to check the diversity views and group tests.
Run `Rscript --vanilla tests/shotgun_maaslin3.R` and
`Rscript --vanilla tests/functional_maaslin3.R` for the MaAsLin3 workflows.
Run `Rscript --vanilla tests/shotgun_analyses.R` for the CLR, association, ordination, tree and Random Forest checks.
Run `Rscript --vanilla tests/functional_associations.R` for the functional associations and hierarchy.
For HUMAnN run `Rscript --vanilla tests/functional_workflow.R` and
`Rscript --vanilla tests/functional_plots.R`.
See the [preview verification notes](releases/shotgun-preview.md) for Meteor2,
combined sessions, large tables and an optional public dataset.
