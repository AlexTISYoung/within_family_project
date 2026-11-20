library(data.table)
library(dplyr)
library(ggplot2)
library(stringr)
library(ggrepel)
library(RColorBrewer)

script_path <- sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1])
if (is.na(script_path)) {
  script_path <- "scripts/plots/make_rg_plot.R"
}
script_path <- normalizePath(script_path, mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)
source(file.path(project_root, "scripts", "plots", "submitted_tables.R"))
submitted_workbook <- Sys.getenv("WF_SUBMITTED_TABLES", unset = "")

if (requireNamespace("ggpubr", quietly = TRUE)) {
  theme_set(ggpubr::theme_pubr())
} else {
  theme_set(theme_classic(base_size = 14))
}

cross_trait_results_path <- Sys.getenv(
  "CROSS_TRAIT_RESULTS_PATH",
  unset = file.path(project_root, "processed", "genomic_sem_local", "cross_trait_v2_filters", "cross_trait_results_numeric.tsv")
)
figure_out_dir <- Sys.getenv(
  "WITHIN_FAMILY_FIGURE_OUT_DIR",
  unset = file.path(project_root, "processed", "figures", "v2")
)

format_phenotype <- function(phenotype) {
  case_when(
    phenotype %in% c("adhd", "bmi", "copd", "ea", "hdl") ~ toupper(phenotype),
    phenotype == "nonhdl" ~ "Non-HDL",
    phenotype == "fev" ~ "FEV1",
    phenotype == "agemenarche" ~ "Age-at-menarche",
    phenotype == "bps" ~ "BPS",
    phenotype == "bpd" ~ "BPD",
    phenotype == "cognition" ~ "Cognitive performance",
    phenotype == "depsymp" ~ "Depressive symptoms",
    phenotype == "eversmoker" ~ "Ever-smoker",
    phenotype == "dpw" ~ "Drinks-per-week",
    phenotype == "hayfever" ~ "Allergic rhinitis",
    phenotype == "health" ~ "Self-rated health",
    phenotype == "hhincome" ~ "Household income",
    phenotype == "swb" ~ "Subjective well-being",
    phenotype == "nchildren" ~ "Number of children",
    phenotype == "nearsight" ~ "Myopia",
    phenotype == "aud" ~ "Alcohol use disorder",
    phenotype == "cpd" ~ "Cigarettes per day",
    phenotype == "aafb" ~ "Age at first birth (women)",
    phenotype == "morningperson" ~ "Morning person",
    phenotype == "income" ~ "Individual income",
    TRUE ~ str_to_title(phenotype)
  )
}

format_pair <- function(pheno1, pheno2) {
  paste(format_phenotype(pheno1), format_phenotype(pheno2), sep = " x ")
}

format_pair_phenotype <- function(phenotype) {
  case_when(
    phenotype == "aafb" ~ "AAFB",
    phenotype == "agemenarche" ~ "Age menarche",
    phenotype == "aud" ~ "AUD",
    phenotype == "bmi" ~ "BMI",
    phenotype == "bps" ~ "BPS",
    phenotype == "bpd" ~ "BPD",
    phenotype == "copd" ~ "COPD",
    phenotype == "cpd" ~ "CPD",
    phenotype == "ea" ~ "EA",
    phenotype == "fev" ~ "FEV1",
    phenotype == "hdl" ~ "HDL",
    phenotype == "nonhdl" ~ "Non-HDL",
    phenotype == "cognition" ~ "Cognition",
    phenotype == "depsymp" ~ "Dep. symptoms",
    phenotype == "eversmoker" ~ "Ever-smoker",
    phenotype == "dpw" ~ "Drinks/week",
    phenotype == "hhincome" ~ "HH income",
    phenotype == "nchildren" ~ "No. children",
    phenotype == "nearsight" ~ "Myopia",
    phenotype == "morningperson" ~ "Morning person",
    phenotype == "health" ~ "Self-rated health",
    phenotype == "income" ~ "Income",
    TRUE ~ str_to_title(phenotype)
  )
}

format_pair_label <- function(pheno1, pheno2) {
  paste(format_pair_phenotype(pheno1), format_pair_phenotype(pheno2), sep = " x ")
}

plot_palette <- function(n) {
  palette1 <- c(
    "#E93993", "#FF8F1F", "#00441B", "#7850A4", "#028189", "#67001F",
    "#CCEBDE", "#B2BFDC", "#C46627", "#10258A", "#E73B3C", "#DDDDDD",
    "#FCD3E6", "#B9E07A", "#A3F6FF", "#FFFF69", "#47AA42", "#A0DBD0",
    "#5791C2", "#E9B82D", "#FC9284", "#CEB8D7", "#FDC998", "#ADADAD",
    "#525252", "#FE69FC", "#A0D99B", "#4B1DB7"
  )
  if (n <= length(palette1)) return(palette1[seq_len(n)])
  qual <- brewer.pal.info[brewer.pal.info$category == "qual", ]
  extras <- unlist(mapply(brewer.pal, qual$maxcolors, rownames(qual)))
  c(palette1, extras[seq_len(n - length(palette1))])
}

process_data <- function() {
  if (!nzchar(submitted_workbook) && !file.exists(cross_trait_results_path)) {
    stop("Missing cross-trait results: ", cross_trait_results_path)
  }

  input <- if (nzchar(submitted_workbook)) submitted_cross_trait(submitted_workbook, project_root) else fread(cross_trait_results_path)
  input %>%
    filter(status == "success") %>%
    filter(included_in_p_adjustment) %>%
    filter(!is.na(direct_rg), !is.na(pop_rg), !is.na(direct_rg_se), !is.na(pop_rg_se)) %>%
    mutate(
      phenotype = paste(pheno1, pheno2, sep = "_"),
      label = format_pair(pheno1, pheno2),
      compact_label = format_pair_label(pheno1, pheno2),
      direct_rg_lo = direct_rg - 1.96 * direct_rg_se,
      direct_rg_hi = direct_rg + 1.96 * direct_rg_se,
      pop_rg_lo = pop_rg - 1.96 * pop_rg_se,
      pop_rg_hi = pop_rg + 1.96 * pop_rg_se
    )
}

create_density_plot <- function(save = TRUE) {
  dir.create(figure_out_dir, recursive = TRUE, showWarnings = FALSE)

  dat <- process_data()
  dat_points <- dat %>% filter(!is.na(p_adj), p_adj < 0.01)
  n_points <- max(1, nrow(dat_points))
  palette <- plot_palette(n_points)

  p <- ggplot(dat, aes(x = pop_rg, y = direct_rg)) +
    stat_density_2d(aes(fill = after_stat(level)), geom = "polygon", show.legend = FALSE) +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    geom_abline(intercept = 0, slope = 1, linetype = "solid", color = "gray70") +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_vline(xintercept = 0, linetype = "dotted") +
    coord_cartesian(xlim = c(-0.60, 0.85), ylim = c(-0.60, 0.65), expand = FALSE, clip = "off") +
    xlab("Genetic correlation (population effects)") +
    ylab("Genetic correlation (direct genetic effects)") +
    geom_point(
      data = dat_points,
      aes(x = pop_rg, y = direct_rg, colour = label, shape = label),
      alpha = 0.75,
      size = 2.2
    ) +
    geom_linerange(
      data = dat_points,
      aes(x = pop_rg, ymin = direct_rg_lo, ymax = direct_rg_hi, color = label),
      alpha = 0.75,
      linewidth = 0.45
    ) +
    geom_linerange(
      data = dat_points,
      aes(y = direct_rg, xmin = pop_rg_lo, xmax = pop_rg_hi, color = label),
      alpha = 0.75,
      linewidth = 0.45
    ) +
    geom_label_repel(
      data = dat_points,
      aes(x = pop_rg, y = direct_rg, label = compact_label),
      box.padding = 0.8,
      min.segment.length = 0,
      max.overlaps = Inf,
      seed = 42,
      size = 3.4
    ) +
    scale_colour_manual(values = palette) +
    scale_shape_manual(values = rep(1:25, length.out = n_points)) +
    theme(
      legend.position = "none",
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      plot.margin = margin(12, 70, 12, 70)
    )

  if (save) {
    fwrite(dat, file.path(figure_out_dir, "direct_pop_rg_density_sig_v2_data.tsv"), sep = "\t")
    ggsave(file.path(figure_out_dir, "direct_pop_rg_density_sig_v2.pdf"), p, height = 7.5, width = 11, device = grDevices::cairo_pdf)
    ggsave(file.path(figure_out_dir, "direct_pop_rg_density_sig_v2.png"), p, height = 7.5, width = 11, dpi = 300, device = "png", type = "cairo")
  }
  p
}

create_density_plot(save = TRUE)
