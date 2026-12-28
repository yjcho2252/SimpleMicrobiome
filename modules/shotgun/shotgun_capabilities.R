# Inspect the actual table. Meteor2 can supply either family and a HUMAnN
# community table may legitimately contain no stratified rows.
shotgun_capabilities <- function(profile) {
  list(taxonomic = length(profile$abundance) > 0L,
       functional = !is.null(profile$pathways),
       ranks = names(profile$abundance),
       original_msp = !is.null(profile$original),
       module_types = length(profile$types) > 0L,
       contributions = NROW(profile$contributions) > 0L)
}
