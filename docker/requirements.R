# CRAN packages are pre-built binaries from the Posit Package Manager snapshot in CRAN_SNAPSHOT (see docker/Dockerfile),
# so every build gets the same versions. GitHub packages are pinned to the commits the 1.0.0 image had.
options(repos = c(CRAN = Sys.getenv("CRAN_SNAPSHOT")), Ncpus = parallel::detectCores())
# Package Manager only serves binaries when the user agent names the R version as "R/<version>"
options(HTTPUserAgent = sprintf(
  "R/%s R (%s)", getRversion(), paste(getRversion(), R.version["platform"], R.version["arch"], R.version["os"])
))

install.packages(c("remotes", "BiocManager"))

# Pinned before the rest, so nothing below installs a different version
remotes::install_version("Matrix", version = "1.6-5")
remotes::install_version("RcppEigen", version = "0.3.3.9.3")
# Pin lintr to match CI (.github/workflows/main.yml) and local make lint behaviour.
remotes::install_version("lintr", version = "3.3.0.1")

cran_install <- c(
  # pipeline_steps, worker and tests
  "argparser", "coloc", "data.table", "DBI", "digest", "dplyr", "duckdb", "fs", "futile.logger", "ggplot2", "glmnet",
  "glue", "hms", "httr", "igraph", "jsonlite", "knitr", "redux", "Rfast", "rlang", "rmarkdown", "scales", "stringr",
  "styler", "susieR", "svglite", "testthat", "tibble", "tidyr", "vroom", "withr", "zip",
  # scripts
  "forcats", "furrr", "future", "purrr", "qqman", "R.utils", "readr", "validate",
  # scripts/analysis
  "binom", "epitools", "ggrepel", "gridExtra", "janitor", "prettydoc", "readxl"
)
install.packages(cran_install)

# gpmapr 1.0.1 (for the 1.1.0 API) reached CRAN after the main snapshot
install.packages("gpmapr", repos = "https://p3m.dev/cran/__linux__/bookworm/2026-12-15")

# Bioconductor 3.16 is the release for R 4.2
biocmanager_install <- c("biomaRt", "GenomeInfoDb", "VariantAnnotation")
BiocManager::install(biocmanager_install, version = "3.16", update = FALSE, ask = FALSE)

github_install <- c(
  "mrcieu/genetics.binaRies@2fcd3ee3088b729c7eb34cf2aac9dc2e04fe4412",
  "mrcieu/gwasglue2@c93b3a1fca7d2eae5d40bd62117091b1ad57f0fa",
  "mrcieu/gwasvcf@89154bc50651538a6d7d91494e78c04fcb62bc98"
)
remotes::install_github(github_install, upgrade = "never", repos = BiocManager::repositories(version = "3.16"))

# install.packages only warns when a package fails, so check they are all there
github_packages <- c("genetics.binaRies", "gwasglue2", "gwasvcf")
required <- c("lintr", "gpmapr", cran_install, biocmanager_install, github_packages)
missing <- setdiff(required, rownames(installed.packages()))
if (length(missing) > 0) {
  stop("FATAL ERROR: failed to install: ", paste(missing, collapse = ", "))
}
