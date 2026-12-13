# Data Loading

## Overview

Loads all base inputs required by downstream modules.

## Quick Start

1. Open **Data Loading**. If **Starting SimpleMicrobiome...** appears, wait for the app to enable the data controls.
2. Upload the feature, taxonomy, and metadata tables, or click **Load Example**. To resume a saved session, click **Load Session** in the same browser profile.
3. Confirm the load succeeded and open **Preprocessing**.

## Inputs and Settings

### Feature table upload

- Use an abundance or count matrix with features (ASVs or OTUs) in rows and samples in columns. Put feature IDs in the first column and sample IDs in the header row.
- If orientation/header is wrong, most downstream modules fail silently or show empty selectors.

### Taxonomy table upload

- Maps feature IDs to taxonomic ranks.
- Determines whether modules can display/test at Genus/Species/etc.
- Current modules support taxonomy selection up to `Strain` where available.

### Metadata upload

- Upload a TSV, CSV, TXT, XLSX, or XLS file. For Excel workbooks, the app reads the first worksheet and uses its first row as column headers.
- Use `SampleID` as the first column header. Store IDs with leading zeros as text in Excel so they match the abundance table.
- Defines grouping/covariate columns used throughout app.
- Column types (categorical vs numeric) affect available analyses and model behavior.

### Bundled example datasets

The bundled example datasets are compact, app-ready subsets. They are intended for testing the workflow and learning the modules, not as complete reproductions of the original studies.

#### HMP V3-V5 body-site cohort

- Source: Human Microbiome Project V3-V5 16S rRNA gene data from Qiita study ID 1928.
- Current bundled subset: 80 samples and 2,895 features.
- Biological scope: oral, skin, and stool body habitats, with body-site labels including buccal mucosa, supragingival plaque, tongue dorsum, anterior nares, right antecubital fossa, and stool.
- Metadata columns: `SampleID`, `body_habitat`, `bodysite`, and `host_subject_id`.
- Useful grouping variables: `body_habitat` for broad oral/skin/stool comparisons and `bodysite` for finer body-site comparisons.
- Preparation note: the subset was processed outside SimpleMicrobiome from QIIME 2/DADA2-derived outputs and converted into app-ready abundance, taxonomy, and metadata tables.
- References: Human Microbiome Project Consortium, 2012; Gonzalez et al., 2018.

#### SprockettTH multi-age fecal cohort

- Source: `microbiomeDataSets::SprockettTHData()`.
- Original dataset scope: 16S rRNA gene profiling data from Bolivia, Finland, and Bangladesh, including adults, children, and infants with longitudinal sampling.
- Current bundled subset: Bolivia, Finland, and Bangladesh; 20 subjects per country; 2 fecal/stool timepoints per subject; 120 samples and 1,276 retained features.
- Metadata columns include `Country`, `Subject_ID`, `Sex`, `Age_Days`, `Age_Months`, `Age_Years`, `Age_Group`, `Age_Class`, `Feeding_Status_Corrected`, `Delivery_Mode`, `Community`, `Cohort`, and `Sample_Collection_Date`.
- Useful grouping variables: `Country` for between-country contrasts, `Age_Class` or `Age_Group` for age-related analyses, and `Subject_ID` for paired or repeated-measures workflows where supported.
- References: Sprockett et al., 2020; Subramanian et al., 2014; Vatanen et al., 2016; `microbiomeDataSets` SprockettTHData reference page.

#### Mock Community with Negative Controls

- Includes 27 samples, with 21 mock-community samples and six no-template controls.
- To try **Contaminant Screening** in **Preprocessing**, choose `type` as the negative control column and `NTC` as the negative control value.

### QIIME 2 artifacts

- Upload `table.qza` in the feature-table field and `taxonomy.qza` in the taxonomy field. You can mix QZA and TSV files.
- The app sends QZA files to the configured Converter service and validates the returned TSV tables. In the standalone QZA Converter, use **Taxonomy TSV** and **Feature Table TSV** to download the converted files for upload.

## Results and Exports

When you see **Data ready. Continue to Preprocessing.**, open **Preprocessing**. Use the example download or browser session controls to reuse data.

### Example data load/download

- Selects and loads a known-valid demo set to validate app state quickly.
- Available example datasets include the HMP V3-V5 body-site cohort, the SprockettTH multi-age fecal cohort, and Mock Community with Negative Controls.
- `Load Example` loads the currently selected example dataset into the app.
- **Download Example** exports the currently selected example dataset as a zip file.
- Useful to isolate whether issues are data-specific.
- While the data are being parsed and validated, the file-load status area shows a waiting message and a spinner only during active processing.

### Browser session storage

**Load Session** and **Save Session** sit side by side to the right of the **Data Input** heading.

1. Upload the three input tables or use **Load Example**. **Save Session** becomes available after the data load successfully.
2. Click **Save Session** to store the loaded ASV/OTU abundance matrix, taxonomy table, and metadata in this browser.
3. On a later visit to the same app address in the same browser profile, click **Load Session** to restore the tables directly from browser storage and continue in **Preprocessing**.

**Save Session** stores the originally loaded metadata. To keep edits or columns added during analysis, open [Preprocessing](/manual/preprocessing.html), click **Edit Metadata**, and choose **Download Draft**. On a later visit, upload the exported `sample_metadata.tsv` with the matching feature and taxonomy tables.

Each save replaces the previous saved session for that app address. Clearing the site's browser data removes the saved session. A saved session starts you at the data-loading stage. Apply your preprocessing filters and analysis settings again after restoring it.

### Reset the current session

**Reset All** reloads the app. Download any drafts and results you want to keep before resetting. To resume from a previously saved set of input tables, use **Load Session**.

## Troubleshooting

- Sample IDs overlap across feature table and metadata.
- Feature IDs overlap between feature and taxonomy tables.
- Metadata grouping columns have expected levels and limited missing values.

## References

- Bolyen E, Rideout JR, Dillon MR, Bokulich NA, Abnet CC, et al. 2019. Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2. Nature Biotechnology. 37: 852-857.
- Callahan BJ, McMurdie PJ, Rosen MJ, Han AW, Johnson AJ, et al. 2016. DADA2: High-resolution sample inference from Illumina amplicon data. Nature Methods. 13: 581-583.
- Gonzalez A, Navas-Molina JA, Kosciolek T, McDonald D, Vazquez-Baeza Y, et al. 2018. Qiita: rapid, web-enabled microbiome meta-analysis. Nature Methods. 15: 796-798.
- Human Microbiome Project Consortium. 2012. Structure, function and diversity of the healthy human microbiome. Nature. 486: 207-214.
- Sprockett DD, Martin M, Costello EK, et al. 2020. Microbiota assembly, structure, and dynamics among Tsimane horticulturalists of the Bolivian Amazon. Nature Communications. 11: 3772.
- Subramanian S, Huq S, Yatsunenko T, et al. 2014. Persistent gut microbiota immaturity in malnourished Bangladeshi children. Nature. 510: 417-421.
- Vatanen T, Kostic AD, d'Hennezel E, et al. 2016. Variation in microbiome LPS immunogenicity contributes to autoimmunity in humans. Cell. 165: 842-853.
- microbiomeDataSets SprockettTHData reference: https://microbiome.github.io/microbiomeDataSets/reference/SprockettTHData.html
