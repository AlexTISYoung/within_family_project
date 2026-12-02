#!/usr/bin/env Rscript

## ---------------------------------------------------------------------
## description: run local single-trait GenomicSEM analyses using meta_v2
## ---------------------------------------------------------------------

script_path <- sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1])
if (is.na(script_path)) {
  script_path <- "scripts/genomic_sem/single_trait_genomic_sem_local.R"
}
script_path <- normalizePath(script_path, mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)

args <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% args) {
  cat(paste(
    "Usage: Rscript single_trait_genomic_sem_local.R [options]",
    "  --phenotypes=height,bmi  Select phenotype codes (default: all 34)",
    "  --v2-filters            Use submitted S4 effective-N, MAF and P filters",
    "  --munge-only            Write direct/population sumstats; skip LDSC and h2 compilation",
    "  --without-reference     Fit only direct/population effects, without reference GWAS",
    "  --check-files           Check only the inputs required by the selected mode",
    "  --force-munge           Rebuild existing direct/population sumstats",
    "  --force-ldsc            Refit existing LDSC/h2 outputs",
    "Inputs: GENOMIC_SEM_META_V2_DIR (default: repository data/meta_v2),",
    "        GENOMIC_SEM_REF_DIR (HM3 and, for fits, LD scores), SHEET3_V2_XLSX",
    "Outputs: GENOMIC_SEM_OUT_DIR (use a separate directory for each analysis mode).",
    "Meta inputs: <trait>_meta_v2.sumstats.gz or <trait>/meta_v2.sumstats.gz;",
    "            providing both for the same trait is an error.",
    "Native columns include direct_P and population_P; other schemas are not inferred.",
    sep = "\n"), "\n")
  quit(status = 0)
}
check_only <- "--check-files" %in% args
munge_only <- "--munge-only" %in% args
without_reference <- "--without-reference" %in% args
force_munge <- "--force-munge" %in% args
force_ldsc <- "--force-ldsc" %in% args
use_v2_filters <- "--v2-filters" %in% args
phenotype_arg <- grep("^--phenotypes=", args, value = TRUE)

meta_dir <- Sys.getenv(
  "GENOMIC_SEM_META_V2_DIR",
  unset = file.path(project_root, "data", "meta_v2")
)
ref_dir <- Sys.getenv(
  "GENOMIC_SEM_REF_DIR",
  unset = file.path(project_root, "data", "genomic_sem")
)
out_base <- Sys.getenv(
  "GENOMIC_SEM_OUT_DIR",
  unset = file.path(project_root, "processed", "genomic_sem_local", "single_trait")
)
if (use_v2_filters && !nzchar(Sys.getenv("GENOMIC_SEM_OUT_DIR"))) {
  out_base <- file.path(project_root, "processed", "genomic_sem_local", "single_trait_v2_filters")
}
if (without_reference && !nzchar(Sys.getenv("GENOMIC_SEM_OUT_DIR"))) {
  out_base <- paste0(out_base, "_without_reference")
}
meta_results_path <- Sys.getenv(
  "META_RESULTS_XLSX",
  unset = file.path(project_root, "processed", "package_output", "meta_results.xlsx")
)
sheet3_v2_path <- Sys.getenv(
  "SHEET3_V2_XLSX",
  unset = file.path(project_root, "results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx")
)
if (!file.exists(meta_results_path)) {
  fallback_meta_results <- file.path(ref_dir, "meta_results.xlsx")
  if (file.exists(fallback_meta_results)) {
    meta_results_path <- fallback_meta_results
  }
}

phenotypes <- c(
  "aafb", "adhd", "agemenarche", "asthma", "aud", "bmi", "bpd", "bps",
  "cannabis", "cognition", "copd", "cpd", "depression", "depsymp", "dpw",
  "ea", "eczema", "eversmoker", "extraversion", "fev", "hayfever", "hdl",
  "health", "height", "hhincome", "hypertension", "income", "migraine",
  "morningperson", "nchildren", "nearsight", "neuroticism", "nonhdl", "swb"
)
if (length(phenotype_arg)) {
  requested <- strsplit(sub("^--phenotypes=", "", phenotype_arg[[1]]), ",", fixed = TRUE)[[1]]
  requested <- trimws(requested)
  unknown <- setdiff(requested, phenotypes)
  if (length(unknown)) stop("Unknown phenotype(s): ", paste(unknown, collapse = ", "))
  phenotypes <- requested
}

required_packages <- c("GenomicSEM", "data.table", "dplyr", "stringr", "readxl")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing R package(s): ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
  library(dplyr)
  library(stringr)
})

hm3 <- file.path(ref_dir, "PH3_Reference", "w_hm3.snplist")
ldsc_dir <- file.path(ref_dir, "ld_ref_panel", "eur_w_ld_chr")

reference_trait <- function(pheno) {
  if (pheno %in% c("migraine", "cannabis")) return(NA_character_)
  if (pheno == "aud") return("dpw")
  if (pheno == "copd") return("fev")
  if (pheno == "hypertension") return("bps")
  pheno
}

reference_path <- function(pheno) {
  ref <- reference_trait(pheno)
  if (is.na(ref)) return(NA_character_)
  file.path(ref_dir, "reference_samples", paste0(ref, "_ref"), paste0(ref, "_ref.sumstats.gz"))
}

meta_path <- function(pheno) {
  candidates <- c(
    file.path(meta_dir, paste0(pheno, "_meta_v2.sumstats.gz")),
    file.path(meta_dir, pheno, "meta_v2.sumstats.gz")
  )
  present <- candidates[file.exists(candidates)]
  if (length(present) > 1L) {
    stop("Ambiguous meta_v2 inputs for ", pheno, ": ", paste(present, collapse = "; "),
         ". Keep exactly one flat or nested input in GENOMIC_SEM_META_V2_DIR.")
  }
  if (length(present)) return(present[[1]])
  # Use the flat path in missing-file diagnostics; both accepted layouts are
  # described by --help. Never substitute a file from the reference directory.
  candidates[[1]]
}

required_files <- c(
  hm3_snplist = hm3,
  setNames(vapply(phenotypes, meta_path, character(1)), paste0(phenotypes, "_meta_v2"))
)
if (use_v2_filters) {
  required_files <- c(required_files, sheet3_v2 = sheet3_v2_path)
}
if (!munge_only && !without_reference) {
  ref_files <- vapply(phenotypes, reference_path, character(1))
  ref_files <- ref_files[!is.na(ref_files)]
  required_files <- c(required_files, setNames(ref_files, paste0(names(ref_files), "_reference")))
}
required_dirs <- if (munge_only) character() else c(ldsc_reference_dir = ldsc_dir)

missing_files <- required_files[!file.exists(required_files)]
missing_dirs <- required_dirs[!dir.exists(required_dirs)]
if (length(missing_files) || length(missing_dirs)) {
  message("Missing required local inputs:")
  if (length(missing_files)) {
    for (name in names(missing_files)) message("  file ", name, ": ", missing_files[[name]])
  }
  if (length(missing_dirs)) {
    for (name in names(missing_dirs)) message("  dir  ", name, ": ", missing_dirs[[name]])
  }
  quit(status = 2)
}

message("meta_v2 directory: ", meta_dir)
message("Reference dir: ", ref_dir)
message("Output base: ", out_base)
message("Mode: ", if (munge_only) "munge only" else if (without_reference) "direct/population LDSC" else "LDSC with available reference GWAS")
if (use_v2_filters) {
  message("Using v2 LDSC-style filters from: ", sheet3_v2_path)
}
if (!munge_only && file.exists(meta_results_path)) {
  message("Metadata workbook: ", meta_results_path)
} else if (!munge_only && use_v2_filters) {
  message("Compile step uses effective-N eligibility from the submitted S4 workbook.")
} else if (!munge_only) {
  message("Metadata workbook not found; compile step will skip n_eff_median_direct filtering.")
}

if (check_only) {
  message("All required local inputs are present.")
  quit(status = 0)
}

dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
out_base <- normalizePath(out_base, mustWork = TRUE)
meta_dir <- normalizePath(meta_dir, mustWork = TRUE)
ref_dir <- normalizePath(ref_dir, mustWork = TRUE)
hm3 <- normalizePath(hm3, mustWork = TRUE)
if (!munge_only) {
  ldsc <- paste0(normalizePath(ldsc_dir, mustWork = TRUE), .Platform$file.sep)
}

format_sheet3_phenotype <- function(label) {
  normalized <- str_to_lower(str_squish(label))
  case_when(
    normalized == "height" ~ "height",
    normalized == "bmi" ~ "bmi",
    normalized == "educational attainment" ~ "ea",
    normalized == "adhd" ~ "adhd",
    normalized == "non-hdl cholesterol" ~ "nonhdl",
    normalized == "number of children" ~ "nchildren",
    normalized == "hdl cholesterol" ~ "hdl",
    normalized == "age at first birth (women)" ~ "aafb",
    normalized == "self-rated health" ~ "health",
    normalized == "blood pressure (systolic)" ~ "bps",
    normalized == "blood pressure (diastolic)" ~ "bpd",
    normalized == "neuroticism" ~ "neuroticism",
    normalized == "depressive symptoms" ~ "depsymp",
    normalized == "subjective well-being" ~ "swb",
    normalized == "migraine" ~ "migraine",
    normalized == "drinks per week" ~ "dpw",
    normalized == "allergic rhinitis" ~ "hayfever",
    normalized == "age-at-menarche" ~ "agemenarche",
    normalized == "fev1" ~ "fev",
    normalized == "cigarettes per day" ~ "cpd",
    normalized == "ever-smoker" ~ "eversmoker",
    normalized == "morning person" ~ "morningperson",
    normalized == "household income" ~ "hhincome",
    normalized == "cognitive performance" ~ "cognition",
    normalized == "depression" ~ "depression",
    normalized == "hypertension" ~ "hypertension",
    normalized == "asthma" ~ "asthma",
    normalized == "eczema" ~ "eczema",
    normalized == "myopia" ~ "nearsight",
    normalized == "individual income" ~ "income",
    normalized == "extraversion" ~ "extraversion",
    normalized == "alcohol use disorder" ~ "aud",
    normalized == "copd" ~ "copd",
    normalized == "cannabis" ~ "cannabis",
    TRUE ~ NA_character_
  )
}

read_sheet3_v2_thresholds <- function(path) {
  raw <- readxl::read_excel(path, sheet = "Supplementary Table 4", col_names = FALSE)
  if (trimws(raw[[1]][2]) != "Phenotype" || trimws(raw[[3]][2]) != "Direct") {
    stop("Expected submitted Supplementary Table 4 effective-N layout")
  }
  thresholds <- raw[-c(1, 2), 1:4]
  names(thresholds) <- c("label", "n_cohorts", "direct_median_n", "population_median_n")
  thresholds <- thresholds %>%
    filter(!is.na(label), !str_detect(label, "^Note\\.")) %>%
    mutate(
      phenotype = format_sheet3_phenotype(label),
      direct_median_n = as.numeric(direct_median_n),
      population_median_n = as.numeric(population_median_n),
      direct_n_min = 0.8 * direct_median_n,
      population_n_min = 0.8 * population_median_n
    ) %>%
    filter(!is.na(phenotype)) %>%
    select(phenotype, direct_median_n, population_median_n, direct_n_min, population_n_min)
  as.data.table(thresholds)
}

v2_thresholds <- NULL
hm3_snps <- NULL
if (use_v2_filters) {
  v2_thresholds <- read_sheet3_v2_thresholds(sheet3_v2_path)
  missing_thresholds <- setdiff(phenotypes, v2_thresholds$phenotype)
  if (length(missing_thresholds)) {
    stop("Missing sheet3_v2 N thresholds for phenotype(s): ", paste(missing_thresholds, collapse = ", "))
  }
  hm3_snps <- fread(hm3, select = "SNP")$SNP
}

filter_ldsc_v2_effect <- function(meta, pheno, effect, thresholds, hm3_snps, maf_min = 0.05) {
  threshold <- thresholds[phenotype == pheno]
  if (nrow(threshold) != 1) stop("Expected one v2 threshold row for ", pheno)

  n_col <- paste0(effect, "_N")
  z_col <- paste0(effect, "_Z")
  p_col <- paste0(effect, "_P")
  n_min <- threshold[[paste0(effect, "_n_min")]]

  dat <- meta[, c("SNP", "A1", "A2", "freq", n_col, z_col, p_col), with = FALSE]
  setnames(dat, c(n_col, z_col, p_col), c("N", "effect", "P"))
  input_rows <- nrow(dat)

  dat <- dat[
    !is.na(SNP) & SNP %chin% hm3_snps &
      A1 %chin% c("A", "C", "G", "T") &
      A2 %chin% c("A", "C", "G", "T") &
      !is.na(freq) & pmin(freq, 1 - freq) > maf_min &
      !is.na(N) & is.finite(N) & N >= n_min &
      !is.na(effect) & is.finite(effect) &
      !is.na(P) & is.finite(P) & P > 0 & P <= 1
  ]
  duplicate_count <- sum(duplicated(dat$SNP))
  if (duplicate_count) dat <- dat[!duplicated(SNP)]

  stats <- data.table(
    effect = effect,
    input_rows = input_rows,
    output_rows = nrow(dat),
    median_n = threshold[[paste0(effect, "_median_n")]],
    n_min = n_min,
    maf_min = maf_min,
    duplicated_snps_removed = duplicate_count
  )

  list(
    sumstats = dat[, .(SNP, A1, A2, N, effect, P)],
    stats = stats
  )
}

munge_meta_v2 <- function(pheno, meta_file, out_dir, hm3_file, force = FALSE) {
  direct_out <- file.path(out_dir, "direct.sumstats.gz")
  population_out <- file.path(out_dir, "population.sumstats.gz")
  if (!force && file.exists(direct_out) && file.exists(population_out)) {
    message("[", pheno, "] using existing munged files")
    return(invisible(c(direct = direct_out, population = population_out)))
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  message("[", pheno, "] reading meta_v2 sumstats")
  needed <- c(
    "SNP", "freq", "A1", "A2", "direct_N", "direct_Z", "direct_P",
    "population_N", "population_Z", "population_P"
  )
  missing_columns <- setdiff(needed, names(fread(meta_file, nrows = 0)))
  if (length(missing_columns)) {
    stop("Missing native meta_v2 column(s) in ", meta_file, ": ",
         paste(missing_columns, collapse = ", "),
         ". Expected direct_P/population_P; alternative schemas are not inferred.")
  }
  meta <- fread(meta_file, select = needed)

  direct_temp <- file.path(out_dir, "directmunged_temp.sumstats")
  population_temp <- file.path(out_dir, "populationmunged_temp.sumstats")

  if (use_v2_filters) {
    message("[", pheno, "] applying v2 LDSC-style MAF/P/N filters")
    direct_filtered <- filter_ldsc_v2_effect(meta, pheno, "direct", v2_thresholds, hm3_snps)
    population_filtered <- filter_ldsc_v2_effect(meta, pheno, "population", v2_thresholds, hm3_snps)
    fwrite(
      rbindlist(list(direct_filtered$stats, population_filtered$stats), fill = TRUE),
      file.path(out_dir, "ldsc_v2_filter_stats.tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      col.names = TRUE
    )
    direct <- direct_filtered$sumstats
    population <- population_filtered$sumstats
    rm(direct_filtered, population_filtered)
  } else {
    direct <- meta %>%
      select(SNP, A1, A2, direct_N, direct_Z, direct_P) %>%
      rename(N = direct_N, effect = direct_Z, P = direct_P)
    population <- meta %>%
      select(SNP, A1, A2, population_N, population_Z, population_P) %>%
      rename(N = population_N, effect = population_Z, P = population_P)
  }

  fwrite(direct, direct_temp, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA")
  rm(direct)

  fwrite(population, population_temp, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA")
  rm(population, meta)
  gc()

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(out_dir)
  message("[", pheno, "] running GenomicSEM munge")
  munge(files = c(direct_temp, population_temp), hm3 = hm3_file, trait.names = c("direct", "population"))
  unlink(c(direct_temp, population_temp))

  invisible(c(direct = direct_out, population = population_out))
}

get_h2_results <- function(ldsc_output, logfile, outfile, has_reference = TRUE) {
  log <- readLines(logfile)
  h2_lines <- grep("Total Observed Scale h2", log, value = TRUE)
  if (length(h2_lines) < 2) {
    stop("Could not find two Total Observed Scale h2 lines in ", logfile)
  }

  parse_h2 <- function(line) {
    value <- as.numeric(strsplit(strsplit(line, ": ")[[1]][2], " \\(")[[1]][1])
    se <- as.numeric(strsplit(strsplit(line, "\\(")[[1]][2], "\\)")[[1]][1])
    c(h2 = value, se = se)
  }

  direct <- parse_h2(h2_lines[1])
  population <- parse_h2(h2_lines[2])
  cov <- if (has_reference) ldsc_output$V[4, 1] else ldsc_output$V[3, 1]

  h2_diff <- direct[["h2"]] - population[["h2"]]
  h2_diff_var <- direct[["se"]]^2 + population[["se"]]^2 - 2 * cov
  h2_diff_se <- sqrt(h2_diff_var)
  z <- h2_diff / h2_diff_se
  p <- 2 * pnorm(abs(z), lower.tail = FALSE)

  results <- data.table(
    variable = c("direct_h2", "direct_h2_se", "pop_h2", "pop_h2_se", "h2_diff", "h2_diff_se", "z", "p"),
    value = c(direct[["h2"]], direct[["se"]], population[["h2"]], population[["se"]], h2_diff, h2_diff_se, z, p)
  )
  fwrite(results, outfile, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  invisible(results)
}

run_single_trait <- function(pheno) {
  out_dir <- file.path(out_base, pheno)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  h2_file <- file.path(out_dir, paste0("h2_results_", pheno, ".txt"))
  ldsc_file <- file.path(out_dir, paste0("LDSCoutput_", pheno, ".RData"))
  log_file <- file.path(out_dir, paste0(pheno, "_ldsc.log"))

  if (!force_ldsc && file.exists(h2_file) && file.exists(ldsc_file) && file.exists(log_file)) {
    message("[", pheno, "] using existing LDSC/h2 results")
    return(invisible(fread(h2_file)))
  }

  munged <- munge_meta_v2(pheno, meta_path(pheno), out_dir, hm3, force = force_munge)
  ref_ss <- reference_path(pheno)
  has_reference <- !without_reference && !is.na(ref_ss)
  traits <- c(unname(munged[["direct"]]), unname(munged[["population"]]))
  trait_names <- c(paste0(pheno, "_direct"), paste0(pheno, "_pop"))
  if (has_reference) {
    traits <- c(traits, ref_ss)
    trait_names <- c(trait_names, "reference")
  }

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(out_dir)
  message("[", pheno, "] running GenomicSEM LDSC")
  LDSCoutput <- ldsc(
    traits = traits,
    sample.prev = rep(NA, length(traits)),
    population.prev = rep(NA, length(traits)),
    ld = ldsc,
    wld = ldsc,
    trait.names = trait_names,
    ldsc.log = pheno
  )

  save(LDSCoutput, file = ldsc_file)
  get_h2_results(
    ldsc_output = LDSCoutput,
    logfile = log_file,
    outfile = h2_file,
    has_reference = has_reference
  )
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

compile_h2_results <- function() {
  rows <- lapply(phenotypes, function(pheno) {
    h2_file <- file.path(out_base, pheno, paste0("h2_results_", pheno, ".txt"))
    h2 <- fread(h2_file)
    values <- setNames(as.list(as.numeric(h2$value)), h2$variable)
    as.data.table(c(list(phenotype = pheno), values))
  })
  h2_results <- rbindlist(rows, fill = TRUE)

  if (file.exists(meta_results_path)) {
    if (use_v2_filters) {
      keep_phenos <- v2_thresholds[direct_median_n > 5000, phenotype]
      h2_results <- h2_results[phenotype %in% keep_phenos]
    } else {
      meta <- readxl::read_excel(meta_results_path)
      if (all(c("phenotype", "n_eff_median_direct") %in% names(meta))) {
        keep_phenos <- meta %>%
          filter(n_eff_median_direct > 5000) %>%
          pull(phenotype)
        h2_results <- h2_results[phenotype %in% keep_phenos]
      } else {
        warning("Metadata workbook lacks phenotype/n_eff_median_direct columns; skipping filter.")
      }
    }
  } else if (use_v2_filters) {
    keep_phenos <- v2_thresholds[direct_median_n > 5000, phenotype]
      h2_results <- h2_results[phenotype %in% keep_phenos]
  }

  h2_results <- h2_results %>%
    mutate(
      log_p = -log10(p),
      p_adj = p.adjust(p, method = "BH")
    ) %>%
    arrange(desc(log_p))

  numeric_out <- file.path(out_base, "h2_diff_results_numeric.tsv")
  fwrite(as.data.table(h2_results), numeric_out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

  formatted <- h2_results %>%
    mutate(
      phenotype = format_phenotype(phenotype),
      direct_h2 = paste0(round(direct_h2, 3), " (", round(direct_h2_se, 3), ")"),
      pop_h2 = paste0(round(pop_h2, 3), " (", round(pop_h2_se, 3), ")"),
      h2_diff = paste0(round(h2_diff, 3), " (", round(h2_diff_se, 3), ")")
    ) %>%
    select(phenotype, direct_h2, pop_h2, h2_diff, z, p, log_p, p_adj)

  formatted_tsv <- file.path(out_base, "h2_diff_results.tsv")
  formatted_csv <- file.path(out_base, "h2_diff_results.csv")
  fwrite(as.data.table(formatted), formatted_tsv, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  fwrite(as.data.table(formatted), formatted_csv, sep = ",", quote = TRUE, row.names = FALSE, col.names = TRUE)

  if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(formatted, file.path(out_base, "h2_diff_results.xlsx"))
  }

  message("Compiled results:")
  message("  ", numeric_out)
  message("  ", formatted_tsv)
  message("  ", formatted_csv)
  if (requireNamespace("writexl", quietly = TRUE)) {
    message("  ", file.path(out_base, "h2_diff_results.xlsx"))
  }
  invisible(formatted)
}

for (pheno in phenotypes) {
  message("Starting ", pheno)
  if (munge_only) {
    munge_meta_v2(pheno, meta_path(pheno), file.path(out_base, pheno), hm3,
                  force = force_munge)
  } else {
    run_single_trait(pheno)
  }
  message("Finished ", pheno)
}

if (!munge_only) {
  compiled <- compile_h2_results()
  print(compiled)
} else {
  message("Munging complete; no LDSC fits or h2 result compilation were run.")
}
