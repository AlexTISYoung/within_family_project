#!/usr/bin/env Rscript

## ---------------------------------------------------------------------
## description: two-panel EA LDSC h2 forest plot for v2 cohort results
## ---------------------------------------------------------------------

required_packages <- c("dplyr", "readr", "stringr", "metafor")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing R package(s): ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(metafor)
})

script_arg <- commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))]
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[1]) else "scripts/plots/plot_ea_ldsc_h2_forest_v2.R"
script_path <- normalizePath(script_path, mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)

summary_path <- Sys.getenv(
  "EA_LDSC_H2_V2_TSV",
  unset = file.path(project_root, "processed", "package_output", "h2_meta_v2", "ea", "h2_est_ea_v2.tsv")
)
out_dir <- Sys.getenv(
  "EA_LDSC_H2_V2_OUT_DIR",
  unset = file.path(project_root, "processed", "figures", "v2", "h2_meta")
)

if (!file.exists(summary_path)) stop("Missing h2 summary: ", summary_path)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cohort_labels <- c(
  "dutchtwin" = "Dutch Twin",
  "eb" = "Estonian Biobank",
  "estonian_biobank" = "Estonian Biobank",
  "ft" = "FTC",
  "geisinger" = "Geisinger",
  "gs" = "GS",
  "ipsych" = "iPSYCH",
  "ll" = "Lifelines",
  "lifelines" = "Lifelines",
  "mt" = "Minn Twins",
  "minn_twins" = "Minn Twins",
  "qimr" = "QIMR",
  "str" = "STR",
  "ukb" = "UKB"
)

cohort_order <- c(
  "Estonian Biobank",
  "FTC",
  "GS",
  "Lifelines",
  "QIMR",
  "STR",
  "UKB",
  "Dutch Twin",
  "Geisinger",
  "iPSYCH",
  "Minn Twins"
)

format_cohort <- function(cohort) {
  key <- str_to_lower(cohort)
  ifelse(key %in% names(cohort_labels), unname(cohort_labels[key]), cohort)
}

format_p <- function(p) {
  ifelse(is.finite(p) && p < 0.001, "<0.001", formatC(p, digits = 2, format = "f"))
}

read_dat <- read_tsv(summary_path, na = c("", "NA", "NaN", "nan"), show_col_types = FALSE) %>%
  mutate(
    direct_h2 = as.numeric(direct_h2),
    direct_h2_se = as.numeric(direct_h2_se),
    population_h2 = as.numeric(population_h2),
    population_h2_se = as.numeric(population_h2_se),
    direct_h2_var = direct_h2_se^2,
    population_h2_var = population_h2_se^2,
    cohort_label = format_cohort(cohort),
    cohort_label = factor(cohort_label, levels = cohort_order)
  )

model_dat <- read_dat %>%
  filter(
    is.finite(direct_h2),
    is.finite(direct_h2_se),
    is.finite(population_h2),
    is.finite(population_h2_se),
    direct_h2_se > 0,
    population_h2_se > 0,
    direct_h2_se < 0.25
  ) %>%
  arrange(cohort_label)

omitted_dat <- read_dat %>%
  filter(!(cohort %in% model_dat$cohort)) %>%
  mutate(omit_reason = case_when(
    !is.finite(direct_h2) | !is.finite(direct_h2_se) ~ "missing_direct_h2",
    !is.finite(population_h2) | !is.finite(population_h2_se) ~ "missing_population_h2",
    direct_h2_se <= 0 | population_h2_se <= 0 ~ "nonpositive_se",
    direct_h2_se >= 0.25 ~ "direct_h2_se_ge_0.25",
    TRUE ~ "not_used"
  )) %>%
  select(phenotype, cohort, cohort_label, direct_h2, direct_h2_se, population_h2, population_h2_se, omit_reason, source)

if (nrow(model_dat) < 2) stop("Need at least two finite cohort estimates for a forest plot.")

direct_es <- escalc(measure = "GEN", yi = direct_h2, vi = direct_h2_var, data = model_dat, slab = cohort_label)
population_es <- escalc(measure = "GEN", yi = population_h2, vi = population_h2_var, data = model_dat, slab = cohort_label)

direct_res <- rma(yi = yi, vi = vi, data = direct_es, method = "REML")
population_res <- rma(yi = yi, vi = vi, data = population_es, method = "REML")

cohort_out <- model_dat %>%
  transmute(
    phenotype,
    cohort,
    cohort_label = as.character(cohort_label),
    direct_h2,
    direct_h2_se,
    direct_h2_ci_lower = direct_h2 - qnorm(0.975) * direct_h2_se,
    direct_h2_ci_upper = direct_h2 + qnorm(0.975) * direct_h2_se,
    population_h2,
    population_h2_se,
    population_h2_ci_lower = population_h2 - qnorm(0.975) * population_h2_se,
    population_h2_ci_upper = population_h2 + qnorm(0.975) * population_h2_se,
    source
  )

summary_out <- bind_rows(
  tibble(
    phenotype = "ea",
    estimate_type = "direct",
    k = direct_res$k,
    estimate = as.numeric(direct_res$b),
    se = direct_res$se,
    ci_lower = direct_res$ci.lb,
    ci_upper = direct_res$ci.ub,
    z = direct_res$zval,
    p = direct_res$pval,
    Q = direct_res$QE,
    Q_p = direct_res$QEp,
    tau2 = direct_res$tau2,
    tau = sqrt(direct_res$tau2),
    I2 = direct_res$I2
  ),
  tibble(
    phenotype = "ea",
    estimate_type = "population",
    k = population_res$k,
    estimate = as.numeric(population_res$b),
    se = population_res$se,
    ci_lower = population_res$ci.lb,
    ci_upper = population_res$ci.ub,
    z = population_res$zval,
    p = population_res$pval,
    Q = population_res$QE,
    Q_p = population_res$QEp,
    tau2 = population_res$tau2,
    tau = sqrt(population_res$tau2),
    I2 = population_res$I2
  )
)

write_tsv(cohort_out, file.path(out_dir, "ea_ldsc_h2_forest_cohorts_v2.tsv"))
write_tsv(omitted_dat, file.path(out_dir, "ea_ldsc_h2_forest_omitted_v2.tsv"))
write_tsv(summary_out, file.path(out_dir, "ea_ldsc_h2_forest_summary_v2.tsv"))

model_label <- function(res) {
  paste0(
    "RE Model (p = ",
    format_p(res$QEp),
    "; tau = ",
    formatC(sqrt(res$tau2), digits = 3, format = "f"),
    ")"
  )
}

plot_one <- function(res, panel, xlab, xlim, alim, at) {
  forest(
    res,
    header = "Cohort",
    xlab = xlab,
    cex = 0.82,
    refline = 0,
    xlim = xlim,
    alim = alim,
    at = at,
    mlab = model_label(res),
    digits = 2
  )
  mtext(panel, side = 3, adj = 0, line = 0.4, font = 2, cex = 1.25)
}

plot_combined <- function(path, device = c("png", "pdf")) {
  device <- match.arg(device)
  if (device == "png") {
    png(path, width = 11.2, height = 5.2, units = "in", res = 300, type = "cairo")
  } else {
    grDevices::cairo_pdf(path, width = 11.2, height = 5.2)
  }
  op <- par(mfrow = c(1, 2), mar = c(4.1, 4.1, 1.7, 1.4), oma = c(0, 0, 0, 0))
  on.exit({
    par(op)
    dev.off()
  }, add = TRUE)

  plot_one(
    direct_res,
    "A",
    "Observed Outcome",
    xlim = c(-1.75, 1.65),
    alim = c(-1.0, 1.0),
    at = seq(-1.0, 1.0, 0.5)
  )
  plot_one(
    population_res,
    "B",
    "Observed Outcome",
    xlim = c(-0.78, 0.78),
    alim = c(-0.4, 0.4),
    at = seq(-0.4, 0.4, 0.2)
  )
}

plot_combined(file.path(out_dir, "ea_ldsc_h2_forest_combined_v2.png"), "png")
plot_combined(file.path(out_dir, "ea_ldsc_h2_forest_combined_v2.pdf"), "pdf")

message("Wrote EA LDSC h2 forest plot and summaries to ", out_dir)
message(
  "Direct RE h2 = ", formatC(as.numeric(direct_res$b), digits = 4, format = "f"),
  " (SE ", formatC(direct_res$se, digits = 4, format = "f"), "); k = ", direct_res$k
)
message(
  "Population RE h2 = ", formatC(as.numeric(population_res$b), digits = 4, format = "f"),
  " (SE ", formatC(population_res$se, digits = 4, format = "f"), "); k = ", population_res$k
)
