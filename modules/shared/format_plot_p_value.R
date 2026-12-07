format_plot_p_value <- function(pv) {
  if (!is.finite(pv)) return(NA_character_)
  if (pv == 0) return("0")

  parts <- strsplit(sprintf("%.2e", pv), "e", fixed = TRUE)[[1L]]
  exponent <- as.character(as.integer(parts[2L]))
  digits <- strsplit(exponent, "", fixed = TRUE)[[1L]]
  superscripts <- c("\u207b", "\u2070", "\u00b9", "\u00b2", "\u00b3",
                    "\u2074", "\u2075", "\u2076", "\u2077", "\u2078", "\u2079")
  exponent <- paste0(superscripts[match(digits, c("-", as.character(0:9)))], collapse = "")
  paste0(parts[1L], " \u00d7 10", exponent)
}
