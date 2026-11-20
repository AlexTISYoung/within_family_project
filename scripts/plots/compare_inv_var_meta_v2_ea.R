#!/usr/bin/env Rscript

# Compare multivariate and univariate DGE meta-analysis estimates for EA v2.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 2L) {
  stop("Usage: compare_inv_var_meta_v2_ea.R INPUT.sumstats.gz OUTPUT.jpg")
}

input_path <- normalizePath(args[[1]], mustWork = TRUE)
output_path <- args[[2]]
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)

header <- names(fread(cmd = paste("gzip -cd", shQuote(input_path)), nrows = 0L))
univariate_column <- c(
  "direct_uni_Beta",
  "direct_effect_univariate",
  "inv_var_direct"
)
univariate_column <- univariate_column[univariate_column %in% header][1]

if (!"direct_Beta" %in% header || is.na(univariate_column)) {
  stop(
    "Input must contain direct_Beta and one of direct_uni_Beta, ",
    "direct_effect_univariate, or inv_var_direct"
  )
}

plot_data <- fread(
  cmd = paste("gzip -cd", shQuote(input_path)),
  select = c("direct_Beta", univariate_column),
  showProgress = FALSE
)
setnames(plot_data, univariate_column, "univariate_Beta")
plot_data <- plot_data[
  is.finite(direct_Beta) & is.finite(univariate_Beta)
]

if (!nrow(plot_data)) {
  stop("No finite multivariate/univariate estimate pairs found")
}

p <- ggplot(plot_data) +
  geom_point(aes(x = direct_Beta, y = univariate_Beta), alpha = 0.6) +
  geom_abline(intercept = 0, slope = 1, linetype = "solid", color = "gray") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  labs(
    y = "Univariate Meta-Analysis",
    x = "Multivariate Meta-Analysis"
  )

jpeg_cairo <- function(filename, width, height, ...) {
  grDevices::jpeg(
    filename = filename,
    width = width,
    height = height,
    units = "in",
    res = 220,
    type = "cairo",
    ...
  )
}

ggsave(
  filename = output_path,
  plot = p,
  device = jpeg_cairo,
  width = 1252 / 220,
  height = 1252 / 220,
  units = "in",
  dpi = 220
)

message("Complete SNP pairs: ", format(nrow(plot_data), big.mark = ","))
message(
  "Pearson correlation: ",
  format(cor(plot_data$direct_Beta, plot_data$univariate_Beta), digits = 8)
)
message("Wrote: ", normalizePath(output_path, mustWork = TRUE))
