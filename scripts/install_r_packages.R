options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_pkgs <- c("remotes", "data.table", "ggplot2", "dplyr", "coloc", "susieR", "httr", "ieugwasr")
to_install <- cran_pkgs[!cran_pkgs %in% installed.packages()[, "Package"]]
if (length(to_install)) install.packages(to_install, Ncpus = 4)

if (!"TwoSampleMR" %in% installed.packages()[, "Package"]) {
  remotes::install_github("MRCIEU/TwoSampleMR", upgrade = "never")
}
if (!"genetics.binaRies" %in% installed.packages()[, "Package"]) {
  remotes::install_github("MRCIEU/genetics.binaRies", upgrade = "never")
}

for (p in c("coloc", "susieR", "ieugwasr", "TwoSampleMR", "genetics.binaRies", "data.table", "ggplot2", "dplyr")) {
  cat(p, ":", requireNamespace(p, quietly = TRUE), "\n")
}
