# Depending on your OS, installing older versions of packages may require additional compilers or development tools to install,
# e.g. on MacOS, the package RcppThreads requires "cmake" to be built.
Packages_folder_path = "/home/Packages" # set this to the path to the location of the Packages folder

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

# The local copies of packages were downloaded with the following script on 11 December 2026
#targets <- c("parallelly", "Rcpp", "RcppArmadillo", "RcppParallel", "RcppThread", "ggplot2", "ggh4x", "reshape2", "grid")
 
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
