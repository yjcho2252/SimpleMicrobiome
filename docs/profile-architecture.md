# Profile architecture

## Phase 8-1 review

| Earlier duplication | Current owner |
| --- | --- |
| Repeated bar, bubble and comparison registration in app.R | `modules/shared/profile_options.R` |
| Tab labels and identifiers repeated in plot and legend checks | `profile_plot_spec()` |
| Alpha and beta choices repeated across UI and server code | `profile_diversity_methods()` |
| Metadata readers stored in the MetaPhlAn importer | `modules/shotgun/shotgun_metadata.R` |
| Sample selection and column normalization across several data sources | `modules/shotgun/shotgun_data.R` |
| Separate functional and taxonomic sample filtering for plots | `shotgun_plot_matrix()` |

## Session boundaries

The normal launch loads shared helpers and the existing 16S modules.
The shotgun flag loads the additional files in `modules/shotgun`.
Each page runs a single analysis type. `analysis_mode()` reads it from the `mode`
query parameter and defaults to amplicon. `build_ui()` creates only that type's pages, and
`app_server()` registers either `amplicon_server()` or `shotgun_server()`.
Changing **Analysis type** updates the parameter and reloads the page. With data loaded,
a dialog asks first because the reload clears the session.
Plot modules stay shared through their `shotgun` argument. Scripts and styles that both
loaders need belong in `fileload_assets()`, since the other loader is absent from the page.
`disable_jit()` turns off compilation in the app process while the app runs. Queue workers are
separate processes and keep it.
`shotgun_workspace.R` registers a single session-local shotgun workspace.
The loader validates metadata once and publishes both selected profiles together.
The two data views share metadata edits, selection, group order and sample order.
A preview switch chooses the table for display and export. Plots use their own
profile's prepared data regardless of this switch. `shotgun_menu_state()` maps
the loaded profiles to available menus. `shotgun_active_tab()` routes the shared
tab names to the existing shotgun modules.
The amplicon workflow retains its phyloseq object and count-based preprocessing.

`profile_plot_servers()` connects the three plot modules for each mode. It returns
the comparison inputs used by the 16S preview. Functional panels display
“Functional” titles while their original “Pathway” values still drive tab events.
Keep these values stable when changing navigation.

## Data boundaries

- Check `shotgun_capabilities()` on the imported profile. Meteor2 can provide MSP
  or functional tables. Only reported stratified rows enable contribution data.
- In prepared data, rows represent features and columns follow selected SampleIDs.
  Metadata rows follow the same order. Plots receive aligned labels, values,
  metadata and excluded IDs. Functional plots reuse the prepared feature selection.
- `sample_proportions()` produces fractions or percentages and marks undefined
  columns as missing. Raw zeros remain valid. Preserve original MetaPhlAn
  percentages until the user requests rescaling. Keep HUMAnN stratified shares
  separate because they use a denominator for each pathway and sample.
- `shotgun_models.R` supplies MaAsLin3, the association views, the tree, constrained
  ordination and Random Forest with fractions of the preprocessing denominator.
  Taxonomic and functional tables use separate instances of the same module.
  Sample metadata is a separate input so that changing the rank keeps the model variables.
- `compositional_clr()` transforms proportions. Apply it to all classified taxa at a rank
  before display filters so that the reference stays the same. It lives in `modules/shared`
  because queue workers do not load `modules/shotgun`. 16S counts keep their own CLR.
- `function_hierarchy.R` groups functions by a user-supplied hierarchy inside `pathway_data()`.
  Every functional view receives the grouped table. Features in several groups are split equally,
  which preserves sample totals. The grouping details travel in `data$grouping`.
- The association modules use `functional_words()` for fixed interface text only. Never apply
  it to metadata names or feature labels.
- Rank aggregation, input formats and 16S rarefaction stay in their existing
  adapters. Keep data-specific transformations out of the navigation layer.

## Regression checks

Run `Rscript --vanilla tests/profile_workspaces.R` from the project root to
render both analysis types and check the 16S comparison inputs, page isolation,
shared shotgun selection and edits, menu visibility, source switching and percentage handling. The remaining import,
plot, contribution and diversity checks are listed in [Shotgun preview](shotgun-preview.md).
