#!/usr/bin/env Rscript

library(data.table)
library(dplyr)
library(ggplot2)
library(stringr)
library(ggrepel)
library(RColorBrewer)

script_path <- sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1])
if (is.na(script_path)) {
  script_path <- "scripts/plots/make_article_h2_comparison_plot.R"
}
script_path <- normalizePath(script_path, mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)

required_packages <- c("readxl")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing R package(s): ", paste(missing_packages, collapse = ", "))
}

if (requireNamespace("ggpubr", quietly = TRUE)) {
  theme_set(ggpubr::theme_pubr())
} else {
  theme_set(theme_classic(base_size = 14))
}

h2_results_path <- Sys.getenv(
  "H2_RESULTS_PATH",
  unset = file.path(project_root, "processed", "genomic_sem_local", "single_trait_v2_filters", "h2_diff_results_numeric.tsv")
)
article_supp_path <- Sys.getenv(
  "ARTICLE_SUPP_XLSX",
  unset = file.path(Sys.getenv("HOME"), "Downloads", "41588_2022_1062_MOESM4_ESM (4).xlsx")
)
figure_out_dir <- Sys.getenv(
  "WITHIN_FAMILY_FIGURE_OUT_DIR",
  unset = file.path(project_root, "processed", "figures", "v2")
)

if (!file.exists(h2_results_path)) stop("Missing h2 results: ", h2_results_path)
if (!file.exists(article_supp_path)) stop("Missing article supplementary workbook: ", article_supp_path)
dir.create(figure_out_dir, recursive = TRUE, showWarnings = FALSE)

format_phenotype <- function(phenotype) {
  case_when(
    phenotype %in% c("bmi", "ea", "hdl") ~ toupper(phenotype),
    phenotype == "fev" ~ "FEV1",
    phenotype == "agemenarche" ~ "Age-at-menarche",
    phenotype == "bps" ~ "Blood pressure (systolic)",
    phenotype == "cognition" ~ "Cognitive performance",
    phenotype == "depsymp" ~ "Depressive symptoms",
    phenotype == "eversmoker" ~ "Ever-smoker",
    phenotype == "dpw" ~ "Drinks-per-week",
    phenotype == "swb" ~ "Subjective well-being",
    phenotype == "nchildren" ~ "Number of children",
    phenotype == "cpd" ~ "Cigarettes per day",
    phenotype == "aafb" ~ "Age at first birth (women)",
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

parse_ci_estimate <- function(value) {
  text <- str_squish(as.character(value))
  pieces <- str_match(text, "^(-?\\d+(?:\\.\\d+)?) \\((-?\\d+(?:\\.\\d+)?), (-?\\d+(?:\\.\\d+)?)\\)$")
  data.table(
    estimate = as.numeric(pieces[, 2]),
    ci_lower = as.numeric(pieces[, 3]),
    ci_upper = as.numeric(pieces[, 4])
  ) %>%
    mutate(se = (ci_upper - ci_lower) / (2 * 1.96)) %>%
    as.data.table()
}

article_trait_map <- data.table(
  article_phenotype = c(
    "Height",
    "Body mass index (BMI)",
    "Education",
    "Ever smoking",
    "Systolic blood pressure (SBP)",
    "Alcohol consumption",
    "Age at menarche",
    "Age at first birth (AFB)",
    "Number of children",
    "Cognition",
    "Depressive symptoms",
    "Neuroticism",
    "Smoking intensity / cigarettes per day",
    "HDL-cholesterol",
    "Forced expiratory volume (FEV1)",
    "Subjective wellbeing"
  ),
  phenotype = c(
    "height",
    "bmi",
    "ea",
    "eversmoker",
    "bps",
    "dpw",
    "agemenarche",
    "aafb",
    "nchildren",
    "cognition",
    "depsymp",
    "neuroticism",
    "cpd",
    "hdl",
    "fev",
    "swb"
  )
)

article_raw <- readxl::read_excel(article_supp_path, sheet = "ST5 - LDSC SNP h2", skip = 2) %>%
  select(
    article_phenotype = Phenotype,
    article_within_sibship = `Within-sibship SNP h2 estimate (95% C.I.)`
  ) %>%
  filter(!is.na(article_phenotype)) %>%
  mutate(article_phenotype = str_squish(article_phenotype)) %>%
  inner_join(article_trait_map, by = "article_phenotype")

article_estimates <- parse_ci_estimate(article_raw$article_within_sibship)
article <- bind_cols(article_raw, article_estimates) %>%
  rename(
    article_direct_h2 = estimate,
    article_direct_h2_se = se,
    article_direct_h2_ci_lower = ci_lower,
    article_direct_h2_ci_upper = ci_upper
  ) %>%
  as.data.table()

local <- fread(h2_results_path) %>%
  select(phenotype, direct_h2, direct_h2_se) %>%
  as.data.table()

dat <- merge(local, article, by = "phenotype") %>%
  mutate(
    phenotype_label = format_phenotype(phenotype),
    local_direct_h2_lo = direct_h2 - direct_h2_se,
    local_direct_h2_hi = direct_h2 + direct_h2_se,
    article_direct_h2_lo = article_direct_h2 - article_direct_h2_se,
    article_direct_h2_hi = article_direct_h2 + article_direct_h2_se
  ) %>%
  arrange(phenotype_label) %>%
  as.data.table()

comparison_out <- file.path(figure_out_dir, "direct_h2_article_comparison_data.tsv")
fwrite(dat, comparison_out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

n <- length(unique(dat$phenotype_label))
palette <- plot_palette(n)
shapes <- rep(1:25, length.out = n)

p <- ggplot(dat) +
  geom_point(aes(x = article_direct_h2, y = direct_h2, colour = phenotype_label, shape = phenotype_label), size = 2.2) +
  geom_linerange(aes(x = article_direct_h2, ymin = local_direct_h2_lo, ymax = local_direct_h2_hi, color = phenotype_label), linewidth = 0.45) +
  geom_linerange(aes(y = direct_h2, xmin = article_direct_h2_lo, xmax = article_direct_h2_hi, color = phenotype_label), linewidth = 0.45) +
  geom_label_repel(
    aes(x = article_direct_h2, y = direct_h2, label = phenotype_label),
    box.padding = 0.8,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 42,
    size = 4,
    show.legend = FALSE
  ) +
  geom_abline(intercept = 0, slope = 1, linetype = "solid", color = "gray70") +
  geom_hline(yintercept = 0, linetype = "dotted", color = "black") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black") +
  scale_colour_manual(values = palette) +
  scale_shape_manual(values = shapes) +
  labs(
    y = expression(paste("SNP ", italic(h)^2, " (current direct genetic effects)")),
    x = expression(paste("SNP ", italic(h)^2, " (Howe et al. 2022 within-sibship)"))
  ) +
  theme(
    legend.position = c(0.75, 0.23),
    legend.justification = c(0.5, 0.5),
    legend.title = element_blank(),
    legend.background = element_rect(fill = "white", color = "black"),
    legend.key = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  ) +
  guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2))

ggsave(file.path(figure_out_dir, "direct_h2_article_comparison.pdf"), p, height = 10, width = 12, device = grDevices::cairo_pdf)
ggsave(file.path(figure_out_dir, "direct_h2_article_comparison.png"), p, height = 10, width = 12, dpi = 300, device = "png", type = "cairo")

message("Wrote comparison data: ", comparison_out)
message("Wrote plot: ", file.path(figure_out_dir, "direct_h2_article_comparison.pdf"))
message("Wrote plot: ", file.path(figure_out_dir, "direct_h2_article_comparison.png"))
print(dat[, .(phenotype, phenotype_label, direct_h2, direct_h2_se, article_direct_h2, article_direct_h2_se)])
