library(data.table)
library(dplyr)
library(ggplot2)
library(stringr)
library(ggrepel)
library(RColorBrewer)

script_path <- sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1])
if (is.na(script_path)) {
  script_path <- "scripts/plots/make_h2_plot.R"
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

default_h2_results_path <- file.path(
  project_root,
  "processed",
  "genomic_sem_local",
  "single_trait_v2_filters",
  "h2_diff_results_liability_numeric.tsv"
)
if (!file.exists(default_h2_results_path)) {
  default_h2_results_path <- file.path(
    project_root,
    "processed",
    "genomic_sem_local",
    "single_trait_v2_filters",
    "h2_diff_results_numeric.tsv"
  )
}

h2_results_path <- Sys.getenv(
  "H2_RESULTS_PATH",
  unset = default_h2_results_path
)
figure_out_dir <- Sys.getenv(
  "WITHIN_FAMILY_FIGURE_OUT_DIR",
  unset = file.path(project_root, "processed", "figures", "v2")
)

format_phenotype <- function(phenotype) {
  case_when(
    phenotype %in% c("adhd", "bmi", "copd", "ea") ~ toupper(phenotype),
    phenotype == "nonhdl" ~ "Non-HDL cholesterol",
    phenotype == "hdl" ~ "HDL cholesterol",
    phenotype == "fev" ~ "FEV1",
    phenotype == "agemenarche" ~ "Age-at-menarche",
    phenotype == "bps" ~ "Blood pressure (systolic)",
    phenotype == "bpd" ~ "Blood pressure (diastolic)",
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

plot_palette <- function(n) {
  palette1 <- c(
    "#E93993", "#C46627", "#10258A", "#d71a1a", "#3cc035",
    "#5791C2", "#ec5945", "#925bcd", "#00441B", "#028189",
    "#67001F", "#424242", "#ec16e8", "#4B1DB7", "#6e0e10",
    "#377EB8", "#A65628", "#8bad55", "#FF7F00", "#672870",
    "#999999", "#9a4572"
  )
  if (n <= length(palette1)) return(palette1[seq_len(n)])
  qual <- brewer.pal.info[brewer.pal.info$category == "qual", ]
  extras <- unlist(mapply(brewer.pal, qual$maxcolors, rownames(qual)))
  c(palette1, extras[seq_len(n - length(palette1))])
}

h2_plot <- function(save = TRUE) {
  if (!nzchar(submitted_workbook) && !file.exists(h2_results_path)) {
    stop("Missing h2 results: ", h2_results_path)
  }
  dir.create(figure_out_dir, recursive = TRUE, showWarnings = FALSE)

  input <- if (nzchar(submitted_workbook)) submitted_h2(submitted_workbook, project_root) else fread(h2_results_path)
  dat <- input %>%
    filter(!is.na(direct_h2), !is.na(pop_h2), !is.na(direct_h2_se), !is.na(pop_h2_se)) %>%
    # Retain negative estimates, including subjective well-being, from Table 7.
    filter(direct_h2_se < 0.25) %>%
    mutate(
      phenotype_id = phenotype,
      phenotype = format_phenotype(phenotype),
      # Error bars show +/- 1 SE.
      direct_h2_lo = direct_h2 - direct_h2_se,
      direct_h2_hi = direct_h2 + direct_h2_se,
      pop_h2_lo = pop_h2 - pop_h2_se,
      pop_h2_hi = pop_h2 + pop_h2_se
    )
  # Keep trait colours and shapes stable across system collation settings.
  dat$phenotype <- factor(dat$phenotype, levels = sort(unique(dat$phenotype), method = "radix"))

  sig_points <- dat %>% filter(!is.na(p_adj), p_adj < 0.05)
  n <- length(unique(dat$phenotype))
  palette <- plot_palette(n)
  shapes <- rep(1:25, length.out = n)

  p <- ggplot(dat) +
    geom_abline(intercept = 0, slope = 1, linetype = "solid", color = "gray70") +
    geom_hline(yintercept = 0, linetype = "dotted", color = "black") +
    geom_vline(xintercept = 0, linetype = "dotted", color = "black") +
    geom_point(aes(x = pop_h2, y = direct_h2, colour = phenotype, shape = phenotype), size = 2.2) +
    geom_linerange(aes(x = pop_h2, ymin = direct_h2_lo, ymax = direct_h2_hi, color = phenotype), linewidth = 0.45) +
    geom_linerange(aes(y = direct_h2, xmin = pop_h2_lo, xmax = pop_h2_hi, color = phenotype), linewidth = 0.45) +
    geom_label_repel(
      data = sig_points,
      aes(x = pop_h2, y = direct_h2, label = phenotype),
      nudge_x = ifelse(sig_points$phenotype_id == "swb", 0.065, 0),
      box.padding = 0.8,
      min.segment.length = 0,
      max.overlaps = Inf,
      seed = 42,
      size = 4,
      show.legend = FALSE
    ) +
    scale_colour_manual(values = palette) +
    scale_shape_manual(values = shapes) +
    scale_y_continuous(breaks = scales::breaks_width(0.05)) +
    labs(
      y = expression(paste("SNP ", italic(h)^2, " (direct genetic effects)")),
      x = expression(paste("SNP ", italic(h)^2, " (population effects)"))
    ) +
    theme(
      legend.position = "right",
      legend.title = element_blank(),
      legend.background = element_rect(fill = "white", color = "black"),
      legend.key = element_blank(),
      legend.text = element_text(size = 12),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
    ) +
    guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))

  if (save) {
    fwrite(dat, file.path(figure_out_dir, "h2_plot_v2_data.tsv"), sep = "\t")
    ggsave(file.path(figure_out_dir, "h2_plot_v2.pdf"), p, height = 10, width = 14, device = grDevices::cairo_pdf)
    ggsave(file.path(figure_out_dir, "h2_plot_v2.png"), p, height = 10, width = 14, dpi = 300, device = "png", type = "cairo")
    source_label <- if (nzchar(submitted_workbook)) basename(submitted_workbook) else basename(h2_results_path)
    message("Plotted ", nrow(dat), " phenotypes from ", source_label)
  }
  p
}

invisible(h2_plot(save = TRUE))
