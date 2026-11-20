#!/usr/bin/env Rscript

## ---------------------------------------------------------------------
## description: apply LDSC liability-scale conversion to binary-trait h2
## ---------------------------------------------------------------------

required_packages <- c("data.table", "dplyr", "stringr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing R package(s): ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
})

script_path <- sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1])
if (is.na(script_path)) {
  script_path <- "scripts/genomic_sem/apply_liability_scale_h2.R"
}
script_path <- normalizePath(script_path, mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)

input_path <- Sys.getenv(
  "H2_RESULTS_PATH",
  unset = file.path(project_root, "processed", "genomic_sem_local", "single_trait_v2_filters", "h2_diff_results_numeric.tsv")
)
prevalence_path <- Sys.getenv(
  "PREVALENCE_FILE",
  unset = file.path(project_root, "data", "genomic_sem", "prevalences.txt")
)
out_dir <- Sys.getenv(
  "H2_LIABILITY_OUT_DIR",
  unset = dirname(input_path)
)
sample_prev <- as.numeric(Sys.getenv("LDSC_SAMPLE_PREV", unset = "0.5"))

if (!file.exists(input_path)) stop("Missing h2 results: ", input_path)
if (!file.exists(prevalence_path)) stop("Missing prevalence file: ", prevalence_path)
if (!is.finite(sample_prev) || sample_prev <= 0 || sample_prev >= 1) {
  stop("LDSC_SAMPLE_PREV must be between 0 and 1; got ", sample_prev)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

binary_phenos <- c(
  "adhd", "asthma", "aud", "cannabis", "copd", "depression", "eczema",
  "eversmoker", "hayfever", "hypertension", "migraine", "nearsight", "rhinitis"
)
prevalence_key <- c(
  aud = "alcohol_use_disorder",
  rhinitis = "hayfever"
)

liability_factor <- function(sample_prev, population_prev) {
  threshold <- qnorm(1 - population_prev)
  density <- dnorm(threshold)
  population_prev^2 * (1 - population_prev)^2 / (sample_prev * (1 - sample_prev) * density^2)
}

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
    TRUE ~ str_to_title(phenotype)
  )
}

h2 <- fread(input_path)
prevalences <- fread(prevalence_path)
if (!all(c("phenotype", "prev") %in% names(prevalences))) {
  stop("Prevalence file must contain phenotype and prev columns: ", prevalence_path)
}

factors <- data.table(
  phenotype = intersect(binary_phenos, h2$phenotype)
) %>%
  mutate(
    prevalence_phenotype = if_else(
      phenotype %in% names(prevalence_key),
      unname(prevalence_key[phenotype]),
      phenotype
    )
  ) %>%
  left_join(
    prevalences %>% select(prevalence_phenotype = phenotype, population_prev = prev),
    by = "prevalence_phenotype"
  ) %>%
  mutate(
    sample_prev = sample_prev,
    liability_factor = liability_factor(sample_prev, population_prev)
  ) %>%
  as.data.table()

missing_prev <- factors[is.na(population_prev) | !is.finite(population_prev) | population_prev <= 0 | population_prev >= 1, phenotype]
if (length(missing_prev)) {
  stop("Missing/invalid population prevalence for binary phenotype(s): ", paste(missing_prev, collapse = ", "))
}

h2_liability <- h2 %>%
  left_join(factors %>% select(phenotype, population_prev, sample_prev, liability_factor), by = "phenotype") %>%
  mutate(
    h2_scale = if_else(!is.na(liability_factor), "liability", "observed"),
    liability_factor = if_else(is.na(liability_factor), 1, liability_factor),
    direct_h2 = direct_h2 * liability_factor,
    direct_h2_se = direct_h2_se * liability_factor,
    pop_h2 = pop_h2 * liability_factor,
    pop_h2_se = pop_h2_se * liability_factor,
    h2_diff = h2_diff * liability_factor,
    h2_diff_se = h2_diff_se * liability_factor,
    log_p = -log10(p),
    p_adj = p.adjust(p, method = "BH")
  ) %>%
  arrange(desc(log_p)) %>%
  as.data.table()

numeric_out <- file.path(out_dir, "h2_diff_results_liability_numeric.tsv")
factors_out <- file.path(out_dir, "h2_liability_prevalence_factors.tsv")
formatted_tsv <- file.path(out_dir, "h2_diff_results_liability.tsv")
formatted_csv <- file.path(out_dir, "h2_diff_results_liability.csv")
formatted_xlsx <- file.path(out_dir, "h2_diff_results_liability.xlsx")

fwrite(h2_liability, numeric_out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
fwrite(factors, factors_out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

formatted <- h2_liability %>%
  mutate(
    phenotype = format_phenotype(phenotype),
    direct_h2 = paste0(round(direct_h2, 3), " (", round(direct_h2_se, 3), ")"),
    pop_h2 = paste0(round(pop_h2, 3), " (", round(pop_h2_se, 3), ")"),
    h2_diff = paste0(round(h2_diff, 3), " (", round(h2_diff_se, 3), ")")
  ) %>%
  select(phenotype, h2_scale, direct_h2, pop_h2, h2_diff, z, p, log_p, p_adj)

fwrite(as.data.table(formatted), formatted_tsv, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
fwrite(as.data.table(formatted), formatted_csv, sep = ",", quote = TRUE, row.names = FALSE, col.names = TRUE)
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(formatted, formatted_xlsx)
}

message("Wrote liability-scale h2 results:")
message("  ", numeric_out)
message("  ", formatted_tsv)
message("  ", formatted_csv)
if (requireNamespace("writexl", quietly = TRUE)) {
  message("  ", formatted_xlsx)
}
message("Wrote prevalence factors:")
message("  ", factors_out)
