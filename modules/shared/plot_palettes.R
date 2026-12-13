additional_plot_palettes <- c(
  "Okabe–Ito" = "okabe_ito",
  "Pastel" = "pastel",
  "Dynamic" = "dynamic",
  "Warm" = "warm",
  "Cool" = "cool"
)

group_plot_palettes <- c("Set2" = "set2", "Dark2" = "dark2", "Paired" = "paired", "Grayscale" = "gray",
                         additional_plot_palettes)

brewer_plot_palettes <- c(set2 = "Set2", dark2 = "Dark2", paired = "Paired")

brewer_plot_colors <- function(n, palette) {
  if (n == 0L) return(character())
  limit <- RColorBrewer::brewer.pal.info[palette, "maxcolors"]
  colors <- RColorBrewer::brewer.pal(max(3L, min(n, limit)), palette)
  if (n <= limit) return(colors[seq_len(n)])
  grDevices::colorRampPalette(colors)(n)
}

group_plot_colors <- function(n, palette) {
  if (n == 0L) return(character())
  if (length(palette) != 1L || is.na(palette) || !palette %in% group_plot_palettes) palette <- "set2"
  if (palette == "gray") return(grDevices::gray.colors(n, start = 0.2, end = 0.85))
  if (palette %in% names(brewer_plot_palettes)) {
    return(brewer_plot_colors(n, brewer_plot_palettes[[palette]]))
  }
  if (palette == "okabe_ito") {
    colors <- grDevices::palette.colors(min(n, 8L), palette = "Okabe-Ito")
    if (n > 8L) colors <- c(colors, grDevices::hcl.colors(n - 8L, "Dynamic"))
    return(unname(colors))
  }
  hcl_palette <- c(pastel = "Pastel 1", dynamic = "Dynamic", warm = "Warm", cool = "Cold")
  grDevices::hcl.colors(n, palette = hcl_palette[[palette]])
}

taxa_plot_palettes <- c(
  "Paired" = "Paired",
  "Polychrome 36" = "Polychrome_36",
  "Custom (HCL 30+ Colors)" = "Custom_HCL",
  "Set1" = "Set1",
  "Set2" = "Set2",
  "Set3" = "Set3",
  "Dark2" = "Dark2",
  "Accent" = "Accent",
  additional_plot_palettes[additional_plot_palettes == "okabe_ito"]
)

taxa_plot_colors <- function(ordered_taxa_levels, palette_choice = "Paired") {
  generate_taxa_colors <- function(n) {
    if (n <= 0L) return(character(0))
    hues <- seq(15, 375, length.out = n + 1L)[seq_len(n)]
    grDevices::hcl(h = hues, c = 100, l = 65)
  }

  num_top_taxa <- length(setdiff(ordered_taxa_levels, "Others"))
  top_taxa_names <- setdiff(ordered_taxa_levels, "Others")

  if (palette_choice == "Polychrome_36") {
    # Reserve light gray for Others.
    colors <- setdiff(grDevices::palette.colors(palette = "Polychrome 36"), "#E4E1E3")
    taxa_base_colors <- c(head(colors, num_top_taxa),
                          generate_taxa_colors(num_top_taxa - length(colors)))
  } else if (palette_choice %in% additional_plot_palettes) {
    taxa_base_colors <- group_plot_colors(num_top_taxa, palette_choice)
  } else if (palette_choice == "Custom_HCL") {
    taxa_base_colors <- generate_taxa_colors(num_top_taxa)
  } else {
    tryCatch({
      taxa_base_colors <- brewer_plot_colors(num_top_taxa, palette_choice)
    }, error = function(e) {
      showNotification(paste0("Warning: RColorBrewer function failed (", e$message, "). Using HCL fallback."), type = "warning", duration = 3)
      taxa_base_colors <- generate_taxa_colors(num_top_taxa)
    })
  }

  names(taxa_base_colors) <- top_taxa_names
  c(taxa_base_colors, "Others" = "gray80")
}

diverging_plot_palettes <- c(
  "Blue - White - Red" = "blue_red",
  "Blue - White - Orange (colorblind friendly)" = "blue_orange",
  "Purple - White - Green" = "purple_green",
  "Teal - White - Brown" = "teal_brown"
)

diverging_plot_colors <- function(palette) {
  if (length(palette) != 1L || !palette %in% diverging_plot_palettes) palette <- "blue_red"
  switch(
    palette,
    blue_red = c("#2166AC", "#F7F7F7", "#B2182B"),
    blue_orange = c("#3B4CC0", "#F7F7F7", "#E66101"),
    purple_green = c("#762A83", "#F7F7F7", "#1B7837"),
    teal_brown = c("#018571", "#F5F5F5", "#A6611A")
  )
}

sequential_plot_palettes <- c(
  "Plasma" = "plasma", "Viridis" = "viridis", "Gray to navy" = "gray_navy",
  "Blues" = "blues", "Teal" = "teal", "Purples" = "purples",
  "Green to blue" = "gnbu"
)

# Muted ramps drop the near-white start so light cells and bubbles stay visible on white.
sequential_plot_colors <- function(palette) {
  if (length(palette) != 1L || !palette %in% sequential_plot_palettes) palette <- "blues"
  muted <- function(colors) colors[3:9]
  switch(
    palette,
    plasma = viridisLite::plasma(256L),
    viridis = viridisLite::viridis(256L),
    gray_navy = c("#D9D9D9", "#6B7B8C", "#253746"),
    blues = muted(grDevices::hcl.colors(9L, "Blues 3", rev = TRUE)),
    teal = muted(grDevices::hcl.colors(9L, "Teal", rev = TRUE)),
    purples = muted(grDevices::hcl.colors(9L, "Purples 3", rev = TRUE)),
    gnbu = muted(RColorBrewer::brewer.pal(9L, "GnBu"))
  )
}

bubble_plot_palettes <- c(sequential_plot_palettes, "Fixed color" = "fixed")

bubble_fixed_color <- "#4A6FA5"

bubble_plot_colors <- function(palette) {
  if (identical(palette, "fixed")) return(NULL)
  sequential_plot_colors(palette)
}
