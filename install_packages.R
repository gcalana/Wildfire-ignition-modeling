# Install exact R package versions

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = "https://cloud.r-project.org")
}

required_packages <- c(
  sf = "1.0-23",
  spatstat = "3.5-0",
  spatstat.linnet = "3.4-0",
  spatstat.geom = "3.6-1",
  raster = "3.6-32",
  devEMF = "4.5-1",
  viridisLite = "0.4-3"
)

for (pkg in names(required_packages)) {
  target_version <- required_packages[[pkg]]
  target_version_for_compare <- gsub("-", ".", target_version)
  
  installed_version <- tryCatch(
    as.character(packageVersion(pkg)),
    error = function(e) NA_character_
  )
  
  if (is.na(installed_version) || installed_version != target_version_for_compare) {
    message("Installing ", pkg, " version ", target_version)
    remotes::install_version(
      package = pkg,
      version = target_version,
      repos = "https://cloud.r-project.org",
      upgrade = "never"
    )
  } else {
    message(pkg, " version ", installed_version, " is already installed.")
  }
}