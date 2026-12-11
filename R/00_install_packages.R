# ==============================================================================
# 00_install_packages.R
# Installs the CRAN packages required by this pipeline (first run only).
# ==============================================================================

required_packages <- c("dplyr", "tidyr", "ggplot2", "patchwork", "scales", "boot")

missing_packages <- required_packages[!required_packages %in% rownames(installed.packages())]
if (length(missing_packages) > 0) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
} else {
  message("All required packages are already installed.")
}
