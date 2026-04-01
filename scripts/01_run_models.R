#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

get_script_path <- function() {
  cmd <- commandArgs(trailingOnly = FALSE)
  file_arg <- cmd[grepl("^--file=", cmd)]
  if (length(file_arg) == 0) stop("Cannot determine script path (missing --file=...)")
  sub("^--file=", "", file_arg[[1]])
}

script_path <- normalizePath(get_script_path())
project_root <- normalizePath(file.path(dirname(script_path), ".."))
setwd(project_root)

source(file.path("R", "marm_modeling.R"))

final_list_rdata <- file.path("data", "final_list.RData")
out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_iter <- 10
quantile_threshold <- 0.20

if (length(args) >= 1) n_iter <- as.integer(args[[1]])
if (length(args) >= 2) quantile_threshold <- as.numeric(args[[2]])

message("Running MARM modeling workflow")
message("- final_list: ", final_list_rdata)
message("- n_iter: ", n_iter)
message("- quantile_threshold: ", quantile_threshold)

all_results <- run_n_iterations(
  final_list_rdata = final_list_rdata,
  n_iter = n_iter,
  quantile_threshold = quantile_threshold
)

dfs <- results_to_dataframes(all_results, n_iter = n_iter)

saveRDS(all_results, file.path(out_dir, "multimodal_all_methods.rds"))
write.csv(dfs$results_df, file.path(out_dir, "multimodal_results_all_methods.csv"), row.names = FALSE)
write.csv(dfs$summary_detailed, file.path(out_dir, "multimodal_summary_detailed.csv"), row.names = FALSE)

message("Done. Outputs written to: ", normalizePath(out_dir))

