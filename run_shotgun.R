# Start the opt-in Shotgun preview from the project root. Normal launches stay unchanged.
withr::with_envvar(c(SIMPLEMICROBIOME_ENABLE_SHOTGUN = "true"), shiny::runApp("."))
