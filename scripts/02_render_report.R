#!/usr/bin/env Rscript

get_script_path <- function() {
  cmd <- commandArgs(trailingOnly = FALSE)
  file_arg <- cmd[grepl("^--file=", cmd)]
  if (length(file_arg) == 0) stop("Cannot determine script path (missing --file=...)")
  sub("^--file=", "", file_arg[[1]])
}

script_path <- normalizePath(get_script_path())
project_root <- normalizePath(file.path(dirname(script_path), ".."))
setwd(project_root)

out_dir <- file.path("results", "report")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message("Rendering report to: ", normalizePath(out_dir))

rmarkdown::render(
  input = file.path("analysis", "report.Rmd"),
  output_dir = out_dir,
  output_file = "report.html",
  clean = TRUE,
  quiet = TRUE
)

message("Done.")

