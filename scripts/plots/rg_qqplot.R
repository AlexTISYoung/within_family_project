#!/usr/bin/env Rscript

## ---------------------------------------------------------------------
## description: QQ plot for direct-vs-population genetic-correlation tests
## ---------------------------------------------------------------------

required_packages <- c("data.table", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing R package(s): ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

script_arg <- commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]
script_path <- sub("^--file=", "", script_arg)
if (is.na(script_path)) script_path <- "scripts/plots/rg_qqplot.R"
script_path <- normalizePath(script_path, mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)
source(file.path(project_root, "scripts", "plots", "submitted_tables.R"))
submitted_workbook <- Sys.getenv("WF_SUBMITTED_TABLES", unset = "")

input_path <- Sys.getenv(
  "RG_QQPLOT_INPUT",
  unset = file.path(
    project_root,
    "processed", "genomic_sem_local", "cross_trait_v2_filters",
    "cross_trait_results_numeric.tsv"
  )
)
output_dir <- Sys.getenv(
  "RG_QQPLOT_OUTPUT_DIR",
  unset = file.path(project_root, "processed", "figures", "v2")
)
output_stem <- Sys.getenv("RG_QQPLOT_OUTPUT_STEM", unset = "rg_inflation_v2_qqplot")

if (!nzchar(submitted_workbook) && !file.exists(input_path)) stop("Missing v2 cross-trait results: ", input_path)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

results <- if (nzchar(submitted_workbook)) as.data.table(submitted_cross_trait(submitted_workbook, project_root)) else fread(input_path)
required_columns <- c("pheno1", "pheno2", "p", "included_in_p_adjustment")
missing_columns <- setdiff(required_columns, names(results))
if (length(missing_columns)) {
  stop("Input is missing column(s): ", paste(missing_columns, collapse = ", "))
}

qq <- results[
  included_in_p_adjustment == TRUE & is.finite(p) & p > 0 & p <= 1,
  .(pheno1, pheno2, p)
]
if (!nrow(qq)) stop("No valid v2 p-values passed the analysis-set filter.")

setorder(qq, p)
qq[, rank := seq_len(.N)]
qq[, expected_p := rank / (.N + 1)]
qq[, observed_log_p := -log10(p)]
qq[, expected_log_p := -log10(expected_p)]

# The ith uniform order statistic follows Beta(i, n + 1 - i) under the null.
qq[, null_lower := -log10(qbeta(0.975, rank, .N + 1 - rank))]
qq[, null_upper := -log10(qbeta(0.025, rank, .N + 1 - rank))]

chi_sq <- qchisq(qq$p, df = 1, lower.tail = FALSE)
median_null_chi_sq <- qchisq(0.5, df = 1, lower.tail = FALSE)
lambda_gc <- median(chi_sq) / median_null_chi_sq

summary <- data.table(
  metric = c(
    "n_tests", "n_phenotypes", "lambda_gc", "median_chi_square",
    "minimum_p", "maximum_observed_log10_p"
  ),
  value = c(
    nrow(qq),
    length(unique(c(qq$pheno1, qq$pheno2))),
    lambda_gc,
    median(chi_sq),
    min(qq$p),
    max(qq$observed_log_p)
  )
)

plot_data_path <- file.path(output_dir, paste0(output_stem, "_data.tsv"))
summary_path <- file.path(output_dir, paste0(output_stem, "_summary.tsv"))
fwrite(qq, plot_data_path, sep = "\t", quote = FALSE)
fwrite(summary, summary_path, sep = "\t", quote = FALSE)

qq_plot <- ggplot(qq, aes(x = expected_log_p, y = observed_log_p)) +
  geom_ribbon(
    aes(ymin = null_lower, ymax = null_upper),
    fill = "grey68", alpha = 0.8
  ) +
  geom_abline(intercept = 0, slope = 1, linewidth = 0.7, colour = "black") +
  geom_point(size = 1.65, colour = "black") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.06))) +
  labs(
    x = "Expected -log10(p)",
    y = "Observed -log10(p)"
  ) +
  theme_minimal(base_size = 13, base_family = "Helvetica") +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey88", linewidth = 0.45),
    axis.title = element_text(size = 14),
    plot.margin = margin(10, 14, 10, 10)
  )

for (extension in c("png", "jpg", "pdf")) {
  output_path <- file.path(output_dir, paste0(output_stem, ".", extension))
  output_device <- switch(
    extension,
    png = function(filename, width, height, units, res, ...) {
      png(filename, width = width, height = height, units = units, res = res, type = "cairo", ...)
    },
    jpg = function(filename, width, height, units, res, ...) {
      jpeg(filename, width = width, height = height, units = units, res = res, type = "cairo", quality = 100, ...)
    },
    pdf = cairo_pdf
  )
  ggsave(
    output_path,
    plot = qq_plot,
    device = output_device,
    width = 7,
    height = 7,
    units = "in",
    dpi = if (extension == "pdf") 300 else 600,
    bg = "white"
  )
  message("Wrote ", output_path)
}

message("Wrote ", plot_data_path)
message("Wrote ", summary_path)
message(sprintf("Analysis set: %d tests; lambda_GC = %.4f", nrow(qq), lambda_gc))
