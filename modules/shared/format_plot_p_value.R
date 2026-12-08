format_plot_p_value <- function(pv) {
  if (!is.finite(pv)) return(NA_character_)
  if (pv == 0) return("0")

  parts <- strsplit(sprintf("%.2e", pv), "e", fixed = TRUE)[[1L]]
  # Plotmath draws the exponent using a regular minus glyph at superscript size.
  sprintf('"%s" %%*%% 10^{%d}', parts[1L], as.integer(parts[2L]))
}
