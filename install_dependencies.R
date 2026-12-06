required_packages <- c(
  "igraph", "Hmisc", "reshape2", "dplyr",
  "ggplot2", "patchwork", "RColorBrewer", "vegan", "showtext"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}

invisible(lapply(required_packages, library, character.only = TRUE))
