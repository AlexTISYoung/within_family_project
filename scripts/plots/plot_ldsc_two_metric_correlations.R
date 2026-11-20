#!/usr/bin/env Rscript

required_packages <- c("dplyr", "tidyr", "stringr", "ggplot2", "readr", "scales", "readxl")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing R package(s): ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(readr)
  library(scales)
})

script_arg <- commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]
script_path <- if (is.na(script_arg)) {
  "scripts/plots/plot_ldsc_two_metric_correlations.R"
} else {
  sub("^--file=", "", script_arg)
}
script_path <- normalizePath(script_path, mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)

results_path <- Sys.getenv(
  "LDSC_TWO_METRIC_INPUT_TSV",
  unset = file.path(project_root, "results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx")
)
out_dir <- Sys.getenv(
  "LDSC_TWO_METRIC_OUT_DIR",
  unset = file.path(
    project_root,
    "processed",
    "figures",
    "v2",
    "ldsc_two_metric_correlations"
  )
)

if (!file.exists(results_path)) {
  stop("Missing LDSC source results: ", results_path)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

category_order <- c(
  "Anthropometric",
  "Biomarkers",
  "Cognition and Education",
  "Socioeconomic",
  "Fertility and Sexual Development",
  "Health",
  "Personality, Well-Being and Skills",
  "Psychiatric",
  "Substance use"
)

category_labels <- c(
  "Anthropometric" = "Anthropometric",
  "Biomarkers" = "Biomarkers",
  "Cognition and Education" = "Cognition &\neducation",
  "Socioeconomic" = "Socioeconomic",
  "Fertility and Sexual Development" = "Fertility &\nsexual dev.",
  "Health" = "Health",
  "Personality, Well-Being and Skills" = "Personality,\nwell-being\n& skills",
  "Psychiatric" = "Psychiatric",
  "Substance use" = "Substance use"
)

metric_spec <- tibble(
  metric = c("direct_population", "direct_avg_ntc"),
  metric_strip = c(
    "A  DGE-population\ncorrelation",
    "B  DGE-average NTC\ncorrelation"
  ),
  estimate_col = c("dir_pop_rg_ldsc", "dir_avgntc_rg_ldsc"),
  se_col = c("dir_pop_rg_se_ldsc", "dir_avgntc_rg_se_ldsc"),
  reference = c(1, 0),
  x_min = c(0.20, -1.05),
  x_max = c(1.50, 1.05)
)

metric_levels <- metric_spec$metric
metric_labels <- setNames(metric_spec$metric_strip, metric_spec$metric)

phenotype_labels <- c(
  "Age at first birth (women)" = "Age at first birth\n(women)",
  "Blood pressure (systolic)" = "Blood pressure\n(systolic)",
  "Blood pressure (diastolic)" = "Blood pressure\n(diastolic)",
  "Educational Attainment" = "Educational attainment",
  "Age-at-menarche" = "Age at menarche"
)

required_columns <- c(
  "phenotype",
  "category",
  "n_eff_median_direct",
  metric_spec$estimate_col,
  metric_spec$se_col
)

phenotype_category <- tibble(
  phenotype = c(
    "Height",
    "BMI",
    "Non-HDL cholesterol",
    "HDL cholesterol",
    "Blood pressure (systolic)",
    "Blood pressure (diastolic)",
    "Educational Attainment",
    "Cognitive performance",
    "Household income",
    "Individual income",
    "Number of children",
    "Age at first birth (women)",
    "Age-at-menarche",
    "Self-rated health",
    "Migraine",
    "Allergic rhinitis",
    "FEV1",
    "Hypertension",
    "Asthma",
    "Eczema",
    "Myopia",
    "COPD",
    "Neuroticism",
    "Subjective well-being",
    "Morning person",
    "Extraversion",
    "ADHD",
    "Depressive symptoms",
    "Depression",
    "Drinks per week",
    "Cigarettes per day",
    "Ever-smoker",
    "Alcohol use disorder",
    "Cannabis"
  ),
  category = c(
    "Anthropometric",
    "Anthropometric",
    "Biomarkers",
    "Biomarkers",
    "Biomarkers",
    "Biomarkers",
    "Cognition and Education",
    "Cognition and Education",
    "Socioeconomic",
    "Socioeconomic",
    "Fertility and Sexual Development",
    "Fertility and Sexual Development",
    "Fertility and Sexual Development",
    "Health",
    "Health",
    "Health",
    "Health",
    "Health",
    "Health",
    "Health",
    "Health",
    "Health",
    "Personality, Well-Being and Skills",
    "Personality, Well-Being and Skills",
    "Personality, Well-Being and Skills",
    "Personality, Well-Being and Skills",
    "Psychiatric",
    "Psychiatric",
    "Psychiatric",
    "Substance use",
    "Substance use",
    "Substance use",
    "Substance use",
    "Substance use"
  )
)

source_data <- if (grepl("\\.xlsx$", results_path, ignore.case=TRUE)) {
  raw <- readxl::read_excel(results_path,sheet="Supplementary Table 4",col_names=FALSE)
  if (trimws(raw[[1]][2]) != "Phenotype" || trimws(raw[[15]][1]) != "LDSC direct-population correlation")
    stop("Expected submitted Supplementary Table 4 layout")
  dat <- raw[-c(1,2),c(1,3,15,16,17,18)]
  names(dat) <- c("phenotype","n_eff_median_direct","dir_pop_rg_ldsc","dir_pop_rg_se_ldsc",
    "dir_avgntc_rg_ldsc","dir_avgntc_rg_se_ldsc")
  dat %>% mutate(across(-phenotype,~suppressWarnings(as.numeric(.x)))) %>%
    filter(!is.na(n_eff_median_direct)) %>% left_join(phenotype_category,by="phenotype")
} else read_tsv(results_path,na=c("","NA","NaN","nan"),show_col_types=FALSE)

missing_columns <- setdiff(required_columns, names(source_data))
if (length(missing_columns)) {
  stop("Input is missing required column(s): ", paste(missing_columns, collapse = ", "))
}

source_data <- source_data %>%
  mutate(n_eff_median_direct = suppressWarnings(as.numeric(n_eff_median_direct)))

if (anyDuplicated(source_data$phenotype)) {
  stop("Input contains duplicate phenotype rows")
}
unknown_categories <- setdiff(unique(na.omit(source_data$category)), category_order)
if (length(unknown_categories)) {
  stop("Input contains unknown categories: ", paste(unknown_categories, collapse = ", "))
}

excluded_low_n <- source_data %>%
  filter(is.na(n_eff_median_direct) | n_eff_median_direct < 5000) %>%
  select(phenotype, category, n_eff_median_direct)

filtered_data <- source_data %>%
  filter(!is.na(n_eff_median_direct), n_eff_median_direct >= 5000) %>%
  mutate(category = factor(category, levels = category_order)) %>%
  arrange(category, desc(n_eff_median_direct)) %>%
  mutate(
    row_number = row_number(),
    row_id = paste0("phenotype_", row_number),
    row_display = recode(phenotype, !!!phenotype_labels, .default = phenotype)
  )

if (nrow(filtered_data) != 32) {
  stop("Expected 32 phenotypes with direct effective N >= 5000; found ", nrow(filtered_data))
}

make_metric_data <- function(data, metric_name, estimate_name, se_name) {
  data %>%
    transmute(
      category,
      phenotype,
      row_id,
      row_display,
      n_eff_direct = n_eff_median_direct,
      metric = metric_name,
      estimate = suppressWarnings(as.numeric(.data[[estimate_name]])),
      standard_error = suppressWarnings(as.numeric(.data[[se_name]]))
    )
}

plot_data <- bind_rows(lapply(seq_len(nrow(metric_spec)), function(index) {
  make_metric_data(
    filtered_data,
    metric_spec$metric[index],
    metric_spec$estimate_col[index],
    metric_spec$se_col[index]
  )
}))

row_order_top_to_bottom <- filtered_data$row_id
row_positions <- tibble(
  row_id = row_order_top_to_bottom,
  y_position = rev(seq_along(row_order_top_to_bottom))
)

plot_data <- plot_data %>%
  left_join(metric_spec, by = "metric") %>%
  left_join(row_positions, by = "row_id") %>%
  mutate(
    category = factor(category, levels = category_order),
    metric = factor(metric, levels = metric_levels),
    has_interval = is.finite(estimate) & is.finite(standard_error) & standard_error >= 0,
    ci_low = if_else(has_interval, estimate - qnorm(0.975) * standard_error, NA_real_),
    ci_high = if_else(has_interval, estimate + qnorm(0.975) * standard_error, NA_real_),
    ci_low_plot = pmax(ci_low, x_min),
    ci_high_plot = pmin(ci_high, x_max),
    estimate_plot = pmin(pmax(estimate, x_min), x_max),
    truncated_left = has_interval & ci_low < x_min,
    truncated_right = has_interval & ci_high > x_max,
    estimate_left = has_interval & estimate < x_min,
    estimate_right = has_interval & estimate > x_max,
    x_range = x_max - x_min,
    x_mid = (x_min + x_max) / 2,
    na_x = x_min + 0.08 * x_range,
    outlier_label = case_when(
      estimate_left ~ paste0("<", formatC(estimate, format = "f", digits = 2)),
      estimate_right ~ paste0(">", formatC(estimate, format = "f", digits = 2)),
      TRUE ~ NA_character_
    ),
    outlier_x = case_when(
      estimate_left ~ x_min + 0.025 * x_range,
      estimate_right ~ x_max - 0.025 * x_range,
      TRUE ~ NA_real_
    ),
    outlier_hjust = if_else(estimate_left, 0, 1)
  )

row_axis <- plot_data %>%
  distinct(row_id, row_display, y_position) %>%
  arrange(y_position)

anchor_data <- crossing(
  metric = metric_levels,
  endpoint = c("lower", "upper")
) %>%
  left_join(metric_spec, by = "metric") %>%
  mutate(
    category = factor("Anthropometric", levels = category_order),
    metric = factor(metric, levels = metric_levels),
    x = if_else(endpoint == "lower", x_min, x_max)
  )

reference_data <- metric_spec %>%
  mutate(metric = factor(metric, levels = metric_levels))

ldsc_color <- "#007C91"

figure <- ggplot(plot_data, aes(y = y_position)) +
  geom_blank(
    data = anchor_data,
    aes(x = x),
    inherit.aes = FALSE
  ) +
  geom_vline(
    data = reference_data,
    aes(xintercept = reference),
    color = "#252525",
    linewidth = 0.38,
    linetype = "22"
  ) +
  geom_segment(
    data = filter(plot_data, has_interval),
    aes(x = ci_low_plot, xend = ci_high_plot, yend = y_position),
    color = ldsc_color,
    linewidth = 0.52,
    lineend = "round"
  ) +
  geom_segment(
    data = filter(plot_data, truncated_left),
    aes(
      x = x_min + 0.045 * x_range,
      xend = x_min,
      yend = y_position
    ),
    color = ldsc_color,
    linewidth = 0.52,
    arrow = grid::arrow(length = grid::unit(1.0, "mm"), type = "open")
  ) +
  geom_segment(
    data = filter(plot_data, truncated_right),
    aes(
      x = x_max - 0.045 * x_range,
      xend = x_max,
      yend = y_position
    ),
    color = ldsc_color,
    linewidth = 0.52,
    arrow = grid::arrow(length = grid::unit(1.0, "mm"), type = "open")
  ) +
  geom_point(
    data = filter(plot_data, has_interval, !estimate_left, !estimate_right),
    aes(x = estimate_plot),
    color = ldsc_color,
    size = 1.65,
    shape = 16
  ) +
  geom_text(
    data = filter(plot_data, has_interval, estimate_left | estimate_right),
    aes(x = outlier_x, label = outlier_label, hjust = outlier_hjust),
    color = ldsc_color,
    size = 1.9,
    fontface = "bold"
  ) +
  geom_text(
    data = filter(plot_data, !has_interval),
    aes(x = na_x, label = "NA"),
    color = "#9AA1A9",
    size = 1.8,
    fontface = "italic",
    hjust = 0
  ) +
  facet_grid(
    rows = vars(category),
    cols = vars(metric),
    scales = "free",
    space = "free_y",
    labeller = labeller(
      category = as_labeller(category_labels),
      metric = as_labeller(metric_labels)
    )
  ) +
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 4),
    labels = scales::label_number(accuracy = 0.1, trim = TRUE),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  scale_y_continuous(
    breaks = row_axis$y_position,
    labels = row_axis$row_display,
    expand = expansion(add = 0.45)
  ) +
  labs(x = "LDSC estimate (95% confidence interval)", y = NULL) +
  theme_bw(base_size = 7.2, base_family = "Arial") +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#E7EAED", linewidth = 0.26),
    panel.border = element_rect(color = "#C9CED4", linewidth = 0.30),
    axis.ticks = element_line(color = "#59636D", linewidth = 0.28),
    axis.ticks.length = grid::unit(1.1, "mm"),
    axis.text.x = element_text(color = "#30363B", size = 6.3),
    axis.text.y = element_text(
      color = "#22272B",
      size = 6.3,
      lineheight = 0.86,
      margin = margin(r = 1.6)
    ),
    axis.title.x = element_text(
      color = "#22272B",
      size = 7.1,
      margin = margin(t = 4.5)
    ),
    strip.background.x = element_rect(
      fill = "#E9EDF1",
      color = "#AEB6BF",
      linewidth = 0.32
    ),
    strip.text.x = element_text(
      color = "#1F252A",
      face = "bold",
      size = 7.0,
      lineheight = 0.90,
      margin = margin(t = 3.0, r = 2.0, b = 3.0, l = 2.0)
    ),
    strip.background.y = element_rect(
      fill = "#F4F6F7",
      color = "#C9CED4",
      linewidth = 0.30
    ),
    strip.text.y.right = element_text(
      angle = 0,
      color = "#3C454D",
      face = "bold",
      size = 5.7,
      lineheight = 0.88,
      margin = margin(t = 1.5, r = 2.2, b = 1.5, l = 2.2)
    ),
    strip.placement = "outside",
    panel.spacing.x = grid::unit(2.0, "mm"),
    panel.spacing.y = grid::unit(1.15, "mm"),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(t = 3.0, r = 3.0, b = 3.0, l = 2.0)
  )

plot_data_out <- plot_data %>%
  transmute(
    category = as.character(category),
    phenotype,
    row_label = str_replace_all(row_display, "\\n", " "),
    n_eff_direct,
    metric = as.character(metric),
    estimate,
    standard_error,
    ci_low,
    ci_high,
    row_position = y_position,
    ci_truncated_left = truncated_left,
    ci_truncated_right = truncated_right
  )

write_tsv(
  plot_data_out,
  file.path(out_dir, "ldsc_direct_population_ntc_correlations_plot_data.tsv"),
  na = "NA"
)
write_tsv(
  excluded_low_n,
  file.path(out_dir, "ldsc_excluded_direct_effective_n_lt_5000.tsv"),
  na = "NA"
)

pdf_path <- file.path(out_dir, "ldsc_direct_population_ntc_correlations.pdf")
png_path <- file.path(out_dir, "ldsc_direct_population_ntc_correlations.png")
ggsave(
  pdf_path,
  figure,
  width = 183,
  height = 218,
  units = "mm",
  device = grDevices::cairo_pdf,
  bg = "white"
)
ggsave(
  png_path,
  figure,
  width = 183,
  height = 218,
  units = "mm",
  dpi = 600,
  device = "png",
  type = "cairo",
  bg = "white"
)

message("Phenotypes plotted: ", n_distinct(plot_data$phenotype))
message(
  "Non-missing LDSC estimates: direct-population = ",
  sum(plot_data$metric == "direct_population" & plot_data$has_interval),
  "; direct-average NTC = ",
  sum(plot_data$metric == "direct_avg_ntc" & plot_data$has_interval)
)
message(
  "Excluded for direct effective N < 5000: ",
  paste(excluded_low_n$phenotype, collapse = ", ")
)
message("Wrote ", pdf_path)
message("Wrote ", png_path)
