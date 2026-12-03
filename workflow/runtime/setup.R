# Restore the pinned packages into this copy of the workflow.
root <- normalizePath(".")
if (!file.exists(file.path(root, "renv.lock"))) stop("Run setup.R from the workflow directory.")
cur_minor <- paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = ".")
if (cur_minor != "4.6") stop("Install R 4.6.x (renv.lock pins 4.6.0) before running setup.R.")
library_path <- file.path(root, ".r-library")
bootstrap <- tempfile("geo-renv-")
dir.create(bootstrap)
dir.create(library_path, showWarnings = FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))
renv_urls <- c("https://cloud.r-project.org/src/contrib/renv_1.3.1.tar.gz",
               "https://cloud.r-project.org/src/contrib/Archive/renv/renv_1.3.1.tar.gz")
for (url in renv_urls) {
  if (requireNamespace("renv", lib.loc = bootstrap, quietly = TRUE)) break
  try(install.packages(url, lib = bootstrap, repos = NULL, type = "source"), silent = TRUE)
}
loadNamespace("renv", lib.loc = bootstrap)
renv::restore(project = root, library = library_path, lockfile = file.path(root, "renv.lock"),
              prompt = FALSE)
