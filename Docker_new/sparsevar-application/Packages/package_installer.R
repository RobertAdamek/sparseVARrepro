# Depending on your OS, installing older versions of packages may require additional compilers or development tools to install,
# e.g. on MacOS, the package RcppThreads requires "cmake" to be built.
Packages_folder_path = "/home/Packages" # set this to the path to the location of the Packages folder

# Installing packages with specific versions from online sources with the remotes package -----
#install.packages("remotes")
#tarballs <- list.files(Packages_folder_path, pattern = "\\.tar\\.gz$", full.names = FALSE)
#tarballs <- tarballs[tarballs != "sparseVARboot_0.5.0.tar.gz"]
#pkg_names <- sub("_.*$", "", tarballs)
#pkg_versions <- sub('.*_', '', tarballs); pkg_versions <- sub(".tar.gz.*$", "", pkg_versions)
#for(i in 1:length(tarballs)){
#  remotes::install_version(
#    package = pkg_names[i],
#    version = pkg_versions[i]
#  )
#}
#install.packages(paste0(Packages_folder_path, "/sparseVARboot_0.6.0.tar.gz"), repos = NULL, type = "source")

# Installing packages directly from the locally saved versions --------------------------------
local_repo <- paste0("file://", normalizePath(Packages_folder_path, winslash = "/", mustWork = TRUE))
tarballs <- list.files(Packages_folder_path, pattern = "\\.tar\\.gz$", full.names = FALSE)
pkg_names <- sub("_.*$", "", tarballs)
install.packages(
  pkgs = unique(pkg_names),
  contriburl = local_repo,
  type = "source",
  dependencies = c("Depends", "Imports", "LinkingTo")
)
#install.packages(paste0(Packages_folder_path, "/sparseVARboot_0.6.0.tar.gz"), repos = NULL, type = "source")
setwd(this.path::here())
# The local copies of packages were downloaded with the following script on 14 December 2026
#targets <- c("ggplot2", "ggh4x", "reshape2", "parallelly", "Rcpp", "RcppArmadillo", "RcppParallel", "RcppThread", "this.path", "readxl")

#repos <- "https://cloud.r-project.org"
#deps <- tools::package_dependencies(
#  packages = targets,
#  db = available.packages(repos = repos),
#  which = c("Depends", "Imports", "LinkingTo"),
#  recursive = TRUE
#)
#all_pkgs <- unique(c(targets, unlist(deps, use.names = FALSE)))
#download.packages(pkgs = all_pkgs, destdir = ".",repos = repos, type = "source")
#tools::write_PACKAGES(dir = ".", type = "source")
