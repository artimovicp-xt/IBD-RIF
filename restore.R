# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

# Run from the checkout root. Install renv only in this project.
stopifnot(getRversion() == "4.4.2", file.exists("renv.lock"))
dir.create(".r-lib", showWarnings = FALSE)
lib <- normalizePath(".r-lib")
.libPaths(c(lib, .Library), include.site = FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))
# The rolling Windows repository no longer carries this compiled release.
if (.Platform$OS.type == "windows" &&
    !file.exists(file.path(lib, "cli", "DESCRIPTION"))) {
  archive <- file.path(tempdir(), "cli_3.6.3.zip")
  download.file("https://packagemanager.posit.co/cran/2025-01-15/bin/windows/contrib/4.4/cli_3.6.3.zip",
                archive, mode = "wb")
  install.packages(archive, lib = lib, repos = NULL, type = "win.binary")
  stopifnot(packageVersion("cli", lib.loc = lib) == "3.6.3")
}
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv", lib = lib)
}
renv::restore(project = getwd(), library = lib, lockfile = "renv.lock",
              prompt = FALSE, clean = FALSE)
