# Shotgun preview verification

## Launch and rollback

The preview is opt-in. Use `source("run_shotgun.R")` from the project root or
set `SIMPLEMICROBIOME_ENABLE_SHOTGUN=true` on a staging server and restart it.
Unset the flag and restart to restore the default 16S interface. Export any
session edits first. The Shiny upload limit remains 100 MiB per request.
Compressed files may expand well beyond this in memory.

## Regression checks

Run each command from the project root with app dependencies and testthat installed.

```sh
Rscript --vanilla tests/profile_workspaces.R
Rscript --vanilla tests/shotgun_import.R
Rscript --vanilla tests/shotgun_workflow.R
Rscript --vanilla tests/shotgun_plots.R
Rscript --vanilla tests/shotgun_diversity.R
Rscript --vanilla tests/shotgun_maaslin3.R
Rscript --vanilla tests/functional_maaslin3.R
Rscript --vanilla tests/shotgun_analyses.R
Rscript --vanilla tests/functional_associations.R
Rscript --vanilla tests/functional_workflow.R
Rscript --vanilla tests/functional_plots.R
Rscript --vanilla tests/contribution.R
Rscript --vanilla tests/meteor.R
Rscript --vanilla tests/benchmark_shotgun.R
```

All regression scripts passed locally on Windows with R 4.5.1.
The synthetic HUMAnN check reads 20,000 rows and 160 samples and verifies
the imported values. A single local comparison measured 2.86 s and 93.0 MiB
before direct numeric parsing and 0.41 s and 77.8 MiB after it. Memory refers
to the increase in peak R vector heap above the pre-import baseline. The
measurement excludes file generation and does not establish server capacity.

## Public fixtures

Download the three files below from the pinned
[bioBakery HMP2 tutorial subset](https://github.com/biobakery/biobakery_workflows/tree/71858b3766f9fbb92b2b9f320496caa6dca939cb/examples/tutorial/stats_vis/input_subset)
into one local directory.

- `HMP2_metadata_subset_multivariable.tsv`
- `metaphlan_taxonomic_profiles.tsv`
- `pathabundance_relab.tsv`

Run `Rscript --vanilla tests/validate_hmp2.R path/to/input_subset`.
The script transposes metadata and renames the two generic Sample headers
in temporary copies. It checks 129 samples, 171 species, 51 community
pathways and 9,309 stratified rows, diversity, percentages and plot rendering.
This checks format compatibility. The original tool versions are unconfirmed.

Additional checks with [Meteor merged test outputs](https://github.com/metagenopolis/meteor/tree/218a907df77cd32745439f6db6bf721899cbe514/meteor/tests/test_merging/expected_output)
covered MSPs, modules, dbCAN MSP sums and rejection of completeness as abundance.

The local Shiny preview passed the two-session Chrome check below, including
Plotly rendering and access to the guide and example metadata.

## Before release

- Open the preview in two separate browser sessions. Load the combined example
  in both. Clear the sample selection in one and verify the other retains six
  samples. Restore selection and open the taxonomic bar and functional bubble plots.
- Recheck upstream changes before merging. The preview was tested against
  the v1.4.3 base commit `fd6788c`.
- Include the new modules, launcher, sample tables and guide when staging changes.
  The Dockerfile already copies modules, sample, www and docs. Use the environment
  flag in the container. Docker build and production load testing remain pending.
