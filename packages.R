# Package versions used for preparation are listed in package_versions.R.
# Installation is deliberately not performed automatically.
required_packages <- c("dplyr", "tidyr", "readr", "ggplot2", "ggrepel",
  "lme4", "lmerTest", "broom", "writexl", "sandwich", "cluster", "patchwork")
if (file.exists("config.R")) {
  config_packages <- new.env(parent = baseenv())
  sys.source("config.R", envir = config_packages)
  if (isTRUE(config_packages$run_paired_ptau_bootstrap))
    required_packages <- c(required_packages, "lmeresampler")
}

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Please install required packages: ", paste(missing_packages, collapse = ", "))
}

invisible(lapply(required_packages, library, character.only = TRUE))
