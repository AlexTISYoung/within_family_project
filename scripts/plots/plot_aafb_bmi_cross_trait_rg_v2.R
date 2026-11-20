#!/usr/bin/env Rscript

## ---------------------------------------------------------------------
## description: AAFB- and BMI-anchored direct-vs-population rg panels
## ---------------------------------------------------------------------

required_packages <- c("data.table", "ggplot2", "cowplot", "colorspace")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing R package(s): ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(cowplot)
  library(colorspace)
})

script_arg <- commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]
script_path <- sub("^--file=", "", script_arg)
if (is.na(script_path)) {
  script_path <- "scripts/plots/plot_aafb_bmi_cross_trait_rg_v2.R"
}
script_path <- normalizePath(script_path, mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)

input_path <- Sys.getenv(
  "CROSS_TRAIT_RESULTS_PATH",
  unset = file.path(
    project_root,
    "processed", "genomic_sem_local", "cross_trait_v2_filters",
    "cross_trait_results_numeric.tsv"
  )
)
output_dir <- Sys.getenv(
  "WITHIN_FAMILY_FIGURE_OUT_DIR",
  unset = file.path(project_root, "processed", "figures", "v2")
)
output_stem <- Sys.getenv(
  "AAFB_BMI_RG_OUTPUT_STEM",
  unset = "aafb_bmi_x_all_rg_v2"
)

submitted_path <- Sys.getenv("WF_SUBMITTED_TABLES", unset="")
if (nzchar(submitted_path)) {
  if (!file.exists(submitted_path)) stop("Missing submitted workbook: ",submitted_path)
  source(file.path(project_root,"scripts/plots/submitted_tables.R"))
} else if (!file.exists(input_path)) stop("Missing v2 cross-trait results: ", input_path)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

phenotype_labels <- c(
  height = "Height",
  bmi = "BMI",
  nonhdl = "Non-HDL cholesterol",
  hdl = "HDL cholesterol",
  bps = "Blood pressure (systolic)",
  bpd = "Blood pressure (diastolic)",
  ea = "EA",
  cognition = "Cognitive performance",
  hhincome = "Household income",
  income = "Individual income",
  nchildren = "Number of children",
  aafb = "Age at first birth (women)",
  agemenarche = "Age-at-menarche",
  health = "Self-rated health",
  migraine = "Migraine",
  hayfever = "Allergic rhinitis",
  fev = "FEV1",
  hypertension = "Hypertension",
  asthma = "Asthma",
  eczema = "Eczema",
  nearsight = "Myopia",
  copd = "COPD",
  neuroticism = "Neuroticism",
  swb = "Subjective well-being",
  morningperson = "Morning person",
  extraversion = "Extraversion",
  adhd = "ADHD",
  depsymp = "Depressive symptoms",
  depression = "Depression",
  dpw = "Drinks per week",
  cpd = "Cigarettes per day",
  eversmoker = "Ever-smoker",
  aud = "Alcohol use disorder",
  cannabis = "Cannabis use"
)

results <- if (nzchar(submitted_path)) {
  as.data.table(submitted_cross_trait(submitted_path,project_root))
} else fread(input_path)
required_columns <- c(
  "pheno1", "pheno2", "direct_rg", "direct_rg_se", "pop_rg", "pop_rg_se",
  "status", "included_in_p_adjustment", "p", "p_adj"
)
missing_columns <- setdiff(required_columns, names(results))
if (length(missing_columns)) {
  stop("Input is missing column(s): ", paste(missing_columns, collapse = ", "))
}

unknown_phenotypes <- setdiff(unique(c(results$pheno1, results$pheno2)), names(phenotype_labels))
if (length(unknown_phenotypes)) {
  stop("Add display labels for: ", paste(unknown_phenotypes, collapse = ", "))
}

analysis_phenotypes <- unique(c(
  results[included_in_p_adjustment == TRUE, pheno1],
  results[included_in_p_adjustment == TRUE, pheno2]
))
analysis_phenotypes <- intersect(names(phenotype_labels), analysis_phenotypes)

prepare_anchor <- function(anchor, panel_title) {
  dat <- results[
    (pheno1 == anchor | pheno2 == anchor) &
      status == "success" &
      included_in_p_adjustment == TRUE &
      is.finite(direct_rg) & is.finite(direct_rg_se) &
      is.finite(pop_rg) & is.finite(pop_rg_se)
  ]
  dat[, other_phenotype := fifelse(pheno1 == anchor, pheno2, pheno1)]
  if (anyDuplicated(dat$other_phenotype)) {
    stop("Duplicate comparisons found for anchor ", anchor)
  }

  expected_n <- length(analysis_phenotypes) - 1L
  if (nrow(dat) != expected_n) {
    stop(
      "Expected ", expected_n, " comparisons for ", anchor,
      "; found ", nrow(dat), "."
    )
  }

  dat[, `:=`(
    anchor = anchor,
    panel = panel_title,
    other_label = unname(phenotype_labels[other_phenotype]),
    direct_rg_lo = direct_rg - direct_rg_se,
    direct_rg_hi = direct_rg + direct_rg_se,
    pop_rg_lo = pop_rg - pop_rg_se,
    pop_rg_hi = pop_rg + pop_rg_se
  )]
  dat[, other_phenotype := factor(other_phenotype, levels = analysis_phenotypes)]
  dat[]
}

aafb <- prepare_anchor("aafb", "A   Age at first birth (AAFB)")
bmi <- prepare_anchor("bmi", "B   BMI")
plot_data <- rbindlist(list(aafb, bmi), use.names = TRUE, fill = TRUE)

plot_data_path <- file.path(output_dir, paste0(output_stem, "_data.tsv"))
fwrite(plot_data, plot_data_path, sep = "\t", quote = FALSE)

phenotype_colours <- setNames(
  qualitative_hcl(length(analysis_phenotypes), palette = "Dark 3"),
  analysis_phenotypes
)
axis_limits <- c(-0.8, 0.8)
axis_breaks <- seq(-0.8, 0.8, by = 0.4)

make_panel <- function(dat, show_x_title = TRUE, show_legend = FALSE) {
  ggplot(dat, aes(x = pop_rg, y = direct_rg, colour = other_phenotype)) +
    geom_abline(
      intercept = 0, slope = 1,
      colour = "grey62", linewidth = 0.65
    ) +
    geom_hline(
      yintercept = 0,
      colour = "grey38", linewidth = 0.45, linetype = "22"
    ) +
    geom_vline(
      xintercept = 0,
      colour = "grey38", linewidth = 0.45, linetype = "22"
    ) +
    geom_segment(
      aes(x = pop_rg_lo, xend = pop_rg_hi, y = direct_rg, yend = direct_rg),
      linewidth = 0.6, alpha = 0.58, show.legend = FALSE
    ) +
    geom_segment(
      aes(x = pop_rg, xend = pop_rg, y = direct_rg_lo, yend = direct_rg_hi),
      linewidth = 0.6, alpha = 0.58, show.legend = FALSE
    ) +
    geom_point(size = 2.65, alpha = 0.96) +
    scale_colour_manual(
      values = phenotype_colours,
      breaks = analysis_phenotypes,
      labels = unname(phenotype_labels[analysis_phenotypes]),
      drop = FALSE,
      name = "Other phenotype"
    ) +
    scale_x_continuous(breaks = axis_breaks, expand = c(0, 0)) +
    scale_y_continuous(breaks = axis_breaks, expand = c(0, 0)) +
    coord_cartesian(xlim=axis_limits,ylim=axis_limits) +
    labs(
      title = unique(dat$panel),
      x = if (show_x_title) "Genetic correlation (population effects)" else NULL,
      y = "Genetic correlation (direct genetic effects)"
    ) +
    guides(
      colour = guide_legend(
        ncol = 5,
        byrow = FALSE,
        override.aes = list(size = 2.7, alpha = 1)
      )
    ) +
    theme_minimal(base_size = 11, base_family = "Helvetica") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.4),
      panel.border = element_rect(colour = "grey30", fill = NA, linewidth = 0.55),
      plot.title = element_text(face = "bold", size = 13.5, hjust = 0, margin = margin(b = 6)),
      axis.title = element_text(size = 11.5),
      axis.text = element_text(size = 10, colour = "grey20"),
      legend.position = if (show_legend) "bottom" else "none",
      legend.direction = "horizontal",
      legend.title = element_text(face = "bold", size = 9.5),
      legend.text = element_text(size = 8.2),
      legend.key.height = grid::unit(0.8, "lines"),
      legend.key.width = grid::unit(0.9, "lines"),
      legend.spacing.x = grid::unit(0.15, "lines"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      plot.margin = margin(8, 10, 8, 8)
    )
}

top_panel <- make_panel(aafb, show_x_title = FALSE)
bottom_panel <- make_panel(bmi, show_x_title = TRUE)
legend_data <- copy(plot_data)
legend_data[, panel := ""]
legend <- get_legend(make_panel(legend_data, show_x_title = TRUE, show_legend = TRUE))

panels <- plot_grid(
  top_panel,
  bottom_panel,
  ncol = 1,
  align = "v",
  axis = "lr",
  rel_heights = c(1, 1)
)

combined_plot <- plot_grid(
  panels,
  legend,
  ncol = 1,
  rel_heights = c(1, 0.30)
)

for (extension in c("png", "jpg", "pdf")) {
  output_path <- file.path(output_dir, paste0(output_stem, ".", extension))
  output_device <- switch(
    extension,
    png = function(filename, width, height, units, res, ...) {
      png(filename, width = width, height = height, units = units, res = res, type = "cairo", ...)
    },
    jpg = function(filename, width, height, units, res, ...) {
      jpeg(
        filename, width = width, height = height, units = units, res = res,
        type = "cairo", quality = 100, ...
      )
    },
    pdf = cairo_pdf
  )
  ggsave(
    output_path,
    plot = combined_plot,
    device = output_device,
    width = 11,
    height = 10.5,
    units = "in",
    dpi = if (extension == "pdf") 300 else 600,
    bg = "white"
  )
  message("Wrote ", output_path)
}

message("Wrote ", plot_data_path)
message("AAFB comparisons: ", nrow(aafb), "; BMI comparisons: ", nrow(bmi))
