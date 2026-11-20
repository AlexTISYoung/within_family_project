#!/usr/bin/env Rscript

## ---------------------------------------------------------------------
## description: run local all-pair cross-trait GenomicSEM analyses
## ---------------------------------------------------------------------

script_path <- sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1])
if (is.na(script_path)) {
  script_path <- "scripts/genomic_sem/cross_trait_genomic_sem.R"
}
script_path <- normalizePath(script_path, mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)

args <- commandArgs(trailingOnly = TRUE)
check_only <- "--check-files" %in% args
compile_only <- "--compile-only" %in% args
force_ldsc <- "--force-ldsc" %in% args || "--force" %in% args
use_v2_filters <- "--v2-filters" %in% args
filtered_table_only <- "--filtered-table-only" %in% args
phenotype_arg <- grep("^--phenotypes=", args, value = TRUE)
pair_arg <- grep("^--pairs=", args, value = TRUE)
max_pairs_arg <- grep("^--max-pairs=", args, value = TRUE)

home <- Sys.getenv("HOME")
ref_dir <- Sys.getenv(
  "GENOMIC_SEM_REF_DIR",
  unset = file.path(project_root, "data", "genomic_sem")
)
munged_base <- Sys.getenv(
  "GENOMIC_SEM_MUNGED_DIR",
  unset = if (use_v2_filters) {
    file.path(project_root, "processed", "genomic_sem_local", "single_trait_v2_filters")
  } else {
    file.path(project_root, "processed", "genomic_sem_local", "package_output")
  }
)
out_base <- Sys.getenv(
  "GENOMIC_SEM_OUT_DIR",
  unset = if (use_v2_filters) {
    file.path(project_root, "processed", "genomic_sem_local", "cross_trait_v2_filters")
  } else {
    file.path(project_root, "processed", "genomic_sem_local", "cross_trait_all")
  }
)
sheet3_v2_path <- Sys.getenv(
  "SHEET3_V2_XLSX",
  unset = file.path(project_root, "results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx")
)

phenotypes <- c(
  "aafb", "adhd", "agemenarche", "asthma", "aud", "bmi", "bpd", "bps",
  "cannabis", "cognition", "copd", "cpd", "depression", "depsymp", "dpw",
  "ea", "eczema", "eversmoker", "extraversion", "fev", "hayfever", "hdl",
  "health", "height", "hhincome", "hypertension", "income", "migraine",
  "morningperson", "nchildren", "nearsight", "neuroticism", "nonhdl", "swb"
)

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
if (use_v2_filters || filtered_table_only) {
  if (!file.exists(sheet3_v2_path)) {
    stop("Missing sheet3_v2 workbook: ", sheet3_v2_path)
  }
  v2_thresholds <- read_sheet3_v2_thresholds(sheet3_v2_path)
}

if (length(phenotype_arg)) {
  requested <- strsplit(sub("^--phenotypes=", "", phenotype_arg[[1]]), ",", fixed = TRUE)[[1]]
  requested <- trimws(requested)
  unknown <- setdiff(requested, phenotypes)
  if (length(unknown)) stop("Unknown phenotype(s): ", paste(unknown, collapse = ", "))
  phenotypes <- requested
}

if (filtered_table_only) {
  keep <- v2_thresholds[direct_median_n >= 5000, phenotype]
  phenotypes <- phenotypes[phenotypes %in% keep]
}

munged_path <- function(pheno, effect) {
  file.path(munged_base, pheno, paste0(effect, ".sumstats.gz"))
}

ldsc_dir <- file.path(ref_dir, "ld_ref_panel", "eur_w_ld_chr")
required_files <- c(
  setNames(vapply(phenotypes, munged_path, character(1), effect = "direct"), paste0(phenotypes, "_direct")),
  setNames(vapply(phenotypes, munged_path, character(1), effect = "population"), paste0(phenotypes, "_population"))
)
if (use_v2_filters || filtered_table_only) {
  required_files <- c(required_files, sheet3_v2 = sheet3_v2_path)
}
required_dirs <- c(ldsc_reference_dir = ldsc_dir)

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

pairs_from_arg <- function(value, pheno_order) {
  chunks <- strsplit(sub("^--pairs=", "", value), ",", fixed = TRUE)[[1]]
  chunks <- trimws(chunks)
  rows <- lapply(chunks, function(chunk) {
    if (grepl(":", chunk, fixed = TRUE)) {
      parts <- strsplit(chunk, ":", fixed = TRUE)[[1]]
    } else if (grepl("_", chunk, fixed = TRUE)) {
      parts <- strsplit(chunk, "_", fixed = TRUE)[[1]]
    } else if (grepl("\\s+[xX]\\s+", chunk)) {
      parts <- strsplit(chunk, "\\s+[xX]\\s+", perl = TRUE)[[1]]
    } else {
      stop("Could not parse pair: ", chunk)
    }
    parts <- trimws(parts[nzchar(parts)])
    if (length(parts) != 2) stop("Could not parse pair: ", chunk)
    unknown <- setdiff(parts, pheno_order)
    if (length(unknown)) stop("Unknown phenotype(s) in pair ", chunk, ": ", paste(unknown, collapse = ", "))
    if (parts[[1]] == parts[[2]]) stop("Pair contains the same phenotype twice: ", chunk)
    idx <- match(parts, pheno_order)
    parts[order(idx)]
  })
  unique(rbindlist(lapply(rows, function(x) data.table(pheno1 = x[[1]], pheno2 = x[[2]]))))
}

all_pairs <- function(pheno_order) {
  idx <- utils::combn(seq_along(pheno_order), 2)
  data.table(pheno1 = pheno_order[idx[1, ]], pheno2 = pheno_order[idx[2, ]])
}

pairs <- if (length(pair_arg)) pairs_from_arg(pair_arg[[1]], phenotypes) else all_pairs(phenotypes)
if (length(max_pairs_arg)) {
  max_pairs <- as.integer(sub("^--max-pairs=", "", max_pairs_arg[[1]]))
  if (is.na(max_pairs) || max_pairs < 1) stop("--max-pairs must be a positive integer")
  pairs <- head(pairs, max_pairs)
}

message("Reference dir: ", ref_dir)
message("Munged input base: ", munged_base)
message("Cross-trait output base: ", out_base)
if (use_v2_filters) {
  message("Using v2-filtered munged files from the local single-trait run.")
  message("v2 threshold workbook: ", sheet3_v2_path)
}
message("Phenotypes: ", length(phenotypes))
message("Pairs: ", nrow(pairs))

if (check_only) {
  message("All required local inputs are present.")
  quit(status = 0)
}

# lavaan 0.6-21 uses detectCores() to bound ncpus; sandboxed macOS sessions can return NA.
if (is.na(parallel::detectCores())) {
  assignInNamespace("detectCores", function(...) 2L, ns = "parallel")
}

ldsc <- paste0(normalizePath(ldsc_dir, mustWork = TRUE), .Platform$file.sep)
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

pair_id <- function(pheno1, pheno2) paste0(pheno1, "_", pheno2)

replace_pheno_names <- function(model, pheno1, pheno2) {
  model <- gsub("pheno1", pheno1, model, fixed = TRUE)
  gsub("pheno2", pheno2, model, fixed = TRUE)
}

fit_usermodel <- function(LDSCoutput, model, label) {
  output <- tryCatch(
    usermodel(LDSCoutput, estimation = "DWLS", model = model, CFIcalc = TRUE, std.lv = TRUE, imp_cov = FALSE),
    error = function(e) {
      message(label, " failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(output) || is.null(output$results)) {
    return(NULL)
  }
  output
}

correlation_model <- function(constrained = FALSE) {
  if (!constrained) {
    return('
      pheno1_direct_std =~ NA*pheno1_direct
      pheno1_pop_std =~ NA*pheno1_pop
      pheno2_direct_std =~ NA*pheno2_direct
      pheno2_pop_std =~ NA*pheno2_pop

      pheno1_direct_std ~~ 1*pheno1_direct_std
      pheno1_pop_std ~~ 1*pheno1_pop_std
      pheno2_direct_std ~~ 1*pheno2_direct_std
      pheno2_pop_std ~~ 1*pheno2_pop_std

      pheno1_direct ~~ 0*pheno1_direct
      pheno1_pop ~~ 0*pheno1_pop
      pheno2_direct ~~ 0*pheno2_direct
      pheno2_pop ~~ 0*pheno2_pop

      pheno1_direct_std ~~ rg1*pheno2_direct_std
      pheno1_pop_std ~~ rg2*pheno2_pop_std

      diff := rg1 - rg2
    ')
  }

  '
    pheno1_direct_std =~ NA*pheno1_direct + start(0.4)*pheno1_direct + h_1*pheno1_direct
    pheno1_pop_std =~ NA*pheno1_pop + start(0.4)*pheno1_pop + h_2*pheno1_pop
    pheno2_direct_std =~ NA*pheno2_direct + start(0.4)*pheno2_direct + h_3*pheno2_direct
    pheno2_pop_std =~ NA*pheno2_pop + start(0.4)*pheno2_pop + h_4*pheno2_pop

    h_1 > 0.0001
    h_2 > 0.0001
    h_3 > 0.0001
    h_4 > 0.0001

    pheno1_direct_std ~~ 1*pheno1_direct_std
    pheno1_pop_std ~~ 1*pheno1_pop_std
    pheno2_direct_std ~~ 1*pheno2_direct_std
    pheno2_pop_std ~~ 1*pheno2_pop_std

    pheno1_direct ~~ 0*pheno1_direct
    pheno1_pop ~~ 0*pheno1_pop
    pheno2_direct ~~ 0*pheno2_direct
    pheno2_pop ~~ 0*pheno2_pop

    pheno1_direct_std ~~ r_dir1_pop1*pheno1_pop_std
    r_dir1_pop1 < .9999
    r_dir1_pop1 > -.9999

    pheno1_direct_std ~~ rg1*pheno2_direct_std
    rg1 < .9999
    rg1 > -.9999

    pheno1_direct_std ~~ r_dir1_pop2*pheno2_pop_std
    r_dir1_pop2 < .9999
    r_dir1_pop2 > -.9999

    pheno1_pop_std ~~ r_pop1_dir2*pheno2_direct_std
    r_pop1_dir2 < .9999
    r_pop1_dir2 > -.9999

    pheno1_pop_std ~~ rg2*pheno2_pop_std
    rg2 < .9999
    rg2 > -.9999

    pheno2_direct_std ~~ r_dir2_pop2*pheno2_pop_std
    r_dir2_pop2 < .9999
    r_dir2_pop2 > -.9999

    diff := rg1 - rg2
  '
}

equality_model <- function(constrained = FALSE) {
  if (!constrained) {
    return('
      pheno1_direct_std =~ NA*pheno1_direct + start(0.4)*pheno1_direct + h_1*pheno1_direct
      pheno1_pop_std =~ NA*pheno1_pop + start(0.4)*pheno1_pop + h_2*pheno1_pop
      pheno2_direct_std =~ NA*pheno2_direct + start(0.4)*pheno2_direct + h_3*pheno2_direct
      pheno2_pop_std =~ NA*pheno2_pop + start(0.4)*pheno2_pop + h_4*pheno2_pop

      pheno1_direct_std ~~ 1*pheno1_direct_std
      pheno1_pop_std ~~ 1*pheno1_pop_std
      pheno2_direct_std ~~ 1*pheno2_direct_std
      pheno2_pop_std ~~ 1*pheno2_pop_std

      pheno1_direct ~~ 0*pheno1_direct
      pheno1_pop ~~ 0*pheno1_pop
      pheno2_direct ~~ 0*pheno2_direct
      pheno2_pop ~~ 0*pheno2_pop

      pheno1_direct_std ~~ rg*pheno2_direct_std
      pheno1_pop_std ~~ rg*pheno2_pop_std

      h_1 > 0.0001
      h_2 > 0.0001
      h_3 > 0.0001
      h_4 > 0.0001
    ')
  }

  '
    pheno1_direct_std =~ NA*pheno1_direct + start(0.4)*pheno1_direct + h_1*pheno1_direct
    pheno1_pop_std =~ NA*pheno1_pop + start(0.4)*pheno1_pop + h_2*pheno1_pop
    pheno2_direct_std =~ NA*pheno2_direct + start(0.4)*pheno2_direct + h_3*pheno2_direct
    pheno2_pop_std =~ NA*pheno2_pop + start(0.4)*pheno2_pop + h_4*pheno2_pop

    h_1 > 0.0001
    h_2 > 0.0001
    h_3 > 0.0001
    h_4 > 0.0001

    pheno1_direct_std ~~ 1*pheno1_direct_std
    pheno1_pop_std ~~ 1*pheno1_pop_std
    pheno2_direct_std ~~ 1*pheno2_direct_std
    pheno2_pop_std ~~ 1*pheno2_pop_std

    pheno1_direct ~~ 0*pheno1_direct
    pheno1_pop ~~ 0*pheno1_pop
    pheno2_direct ~~ 0*pheno2_direct
    pheno2_pop ~~ 0*pheno2_pop

    pheno1_direct_std ~~ r_dir1_pop1*pheno1_pop_std
    r_dir1_pop1 < .9999
    r_dir1_pop1 > -.9999

    pheno1_direct_std ~~ r_dir1_pop2*pheno2_pop_std
    r_dir1_pop2 < .9999
    r_dir1_pop2 > -.9999

    pheno1_pop_std ~~ r_pop1_dir2*pheno2_direct_std
    r_pop1_dir2 < .9999
    r_pop1_dir2 > -.9999

    pheno2_direct_std ~~ r_dir2_pop2*pheno2_pop_std
    r_dir2_pop2 < .9999
    r_dir2_pop2 > -.9999

    pheno1_direct_std ~~ rg*pheno2_direct_std
    pheno1_pop_std ~~ rg*pheno2_pop_std
    rg < .9999
    rg > -.9999
  '
}

get_diff_pval <- function(LDSCoutput, pheno1, pheno2, out_dir) {
  message("Calculating p-value for equality of direct and population rg.")
  model <- replace_pheno_names(equality_model(FALSE), pheno1, pheno2)
  output <- fit_usermodel(LDSCoutput, model, "Equality model")

  if (is.null(output)) {
    message("Equality model failed; rerunning with constraints on latent correlations.")
    model <- replace_pheno_names(equality_model(TRUE), pheno1, pheno2)
    output <- fit_usermodel(LDSCoutput, model, "Constrained equality model")
  }

  if (is.null(output)) {
    message("Could not fit equality model for ", pheno1, " x ", pheno2, "; p-value set to NA.")
    return(NA_real_)
  }

  save(output, file = file.path(out_dir, paste0(pheno1, "_", pheno2, "_chisq_modeloutput.RData")))
  as.numeric(output$modelfit$p_chisq)
}

get_genomicSEM_correlations <- function(LDSCoutput, pheno1, pheno2, out_dir) {
  message("Calculating direct-direct and population-population rg.")
  model <- replace_pheno_names(correlation_model(FALSE), pheno1, pheno2)
  output <- fit_usermodel(LDSCoutput, model, "Correlation model")

  if (is.null(output)) {
    message("Correlation model failed; rerunning with constrained latent correlations.")
    model <- replace_pheno_names(correlation_model(TRUE), pheno1, pheno2)
    output <- fit_usermodel(LDSCoutput, model, "Constrained correlation model")
  }
  if (is.null(output)) stop("Could not fit correlation model for ", pheno1, " x ", pheno2)

  results <- output$results
  loading_rows <- results$op == "=~" & results$rhs %in% c(
    paste0(pheno1, "_direct"), paste0(pheno1, "_pop"),
    paste0(pheno2, "_direct"), paste0(pheno2, "_pop")
  )
  if (any(as.numeric(results$Unstand_Est[loading_rows]) < 0, na.rm = TRUE)) {
    message("One or more latent loadings were negative; rerunning constrained correlation model.")
    model <- replace_pheno_names(correlation_model(TRUE), pheno1, pheno2)
    rerun <- fit_usermodel(LDSCoutput, model, "Sign-corrected correlation model")
    if (!is.null(rerun)) {
      output <- rerun
      results <- output$results
    }
  }

  save(output, file = file.path(out_dir, paste0(pheno1, "_", pheno2, "_modeloutput.RData")))
  results
}

analyze_genomicSEM_results <- function(LDSCoutput, pheno1, pheno2, out_dir) {
  results <- get_genomicSEM_correlations(LDSCoutput, pheno1, pheno2, out_dir)
  p <- get_diff_pval(LDSCoutput, pheno1, pheno2, out_dir)

  direct_results <- results[
    results$lhs == paste0(pheno1, "_direct_std") &
      results$rhs == paste0(pheno2, "_direct_std"),
  ]
  pop_results <- results[
    results$lhs == paste0(pheno1, "_pop_std") &
      results$rhs == paste0(pheno2, "_pop_std"),
  ]
  diff_results <- results[results$lhs == "diff" | results$label == "diff", ]

  if (nrow(direct_results) != 1 || nrow(pop_results) != 1) {
    stop("Could not extract direct/pop rg rows for ", pheno1, " x ", pheno2)
  }

  direct_rg <- as.numeric(direct_results$Unstand_Est)
  direct_rg_se <- as.numeric(direct_results$Unstand_SE)
  pop_rg <- as.numeric(pop_results$Unstand_Est)
  pop_rg_se <- as.numeric(pop_results$Unstand_SE)
  rg_diff <- direct_rg - pop_rg
  rg_diff_se <- if (nrow(diff_results)) as.numeric(diff_results$Unstand_SE[[1]]) else NA_real_

  final_results <- data.table(
    variable = c("direct_rg", "direct_rg_se", "pop_rg", "pop_rg_se", "rg_diff", "rg_diff_se", "p"),
    value = c(direct_rg, direct_rg_se, pop_rg, pop_rg_se, rg_diff, rg_diff_se, p)
  )

  out_file <- file.path(out_dir, paste0(pheno1, "_", pheno2, "_results.txt"))
  fwrite(final_results, out_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  final_results
}

write_pair_status <- function(out_dir, pheno1, pheno2, status, error = NA_character_) {
  fwrite(
    data.table(pheno1 = pheno1, pheno2 = pheno2, status = status, error = error),
    file.path(out_dir, "pair_status.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )
}

run_cross_trait_pair <- function(pheno1, pheno2) {
  id <- pair_id(pheno1, pheno2)
  out_dir <- file.path(out_base, id)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  result_file <- file.path(out_dir, paste0(id, "_results.txt"))
  ldsc_file <- file.path(out_dir, paste0("LDSCoutput_", id, ".RData"))
  log_file <- file.path(out_dir, paste0(id, "_ldsc.log"))

  if (!force_ldsc && file.exists(result_file) && file.exists(ldsc_file) && file.exists(log_file)) {
    message("[", id, "] using existing results")
    write_pair_status(out_dir, pheno1, pheno2, "success")
    return(invisible(TRUE))
  }

  traits <- c(
    munged_path(pheno1, "direct"),
    munged_path(pheno1, "population"),
    munged_path(pheno2, "direct"),
    munged_path(pheno2, "population")
  )
  trait_names <- c(
    paste0(pheno1, "_direct"),
    paste0(pheno1, "_pop"),
    paste0(pheno2, "_direct"),
    paste0(pheno2, "_pop")
  )

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(out_dir)

  message("[", id, "] running GenomicSEM LDSC")
  result <- tryCatch({
    LDSCoutput <- ldsc(
      traits = traits,
      sample.prev = rep(NA, length(traits)),
      population.prev = rep(NA, length(traits)),
      ld = ldsc,
      wld = ldsc,
      trait.names = trait_names,
      ldsc.log = id
    )
    save(LDSCoutput, file = ldsc_file)
    analyze_genomicSEM_results(LDSCoutput, pheno1, pheno2, out_dir)
    write_pair_status(out_dir, pheno1, pheno2, "success")
    TRUE
  }, error = function(e) {
    msg <- conditionMessage(e)
    message("[", id, "] failed: ", msg)
    write_pair_status(out_dir, pheno1, pheno2, "failed", msg)
    FALSE
  })

  invisible(result)
}

as_result_row <- function(pheno1, pheno2) {
  id <- pair_id(pheno1, pheno2)
  out_dir <- file.path(out_base, id)
  result_file <- file.path(out_dir, paste0(id, "_results.txt"))
  status_file <- file.path(out_dir, "pair_status.tsv")
  status <- if (file.exists(status_file)) fread(status_file) else data.table(status = "missing", error = NA_character_)

  base <- data.table(
    pheno1 = pheno1,
    pheno2 = pheno2,
    direct_rg = NA_real_,
    direct_rg_se = NA_real_,
    pop_rg = NA_real_,
    pop_rg_se = NA_real_,
    rg_diff = NA_real_,
    rg_diff_se = NA_real_,
    p = NA_real_,
    status = status$status[[1]],
    error = if ("error" %in% names(status)) status$error[[1]] else NA_character_
  )

  if (!file.exists(result_file)) return(base)

  results <- fread(result_file)
  values <- setNames(as.list(as.numeric(results$value)), results$variable)
  for (nm in intersect(names(values), names(base))) {
    set(base, i = 1L, j = nm, value = values[[nm]])
  }
  base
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

format_est <- function(est, se) {
  ifelse(
    is.na(est),
    NA_character_,
    paste0(round(est, 3), " (", round(se, 3), ")")
  )
}

format_est_or_value <- function(est, se) {
  ifelse(
    is.na(est),
    NA_character_,
    ifelse(is.na(se), as.character(round(est, 3)), paste0(round(est, 3), " (", round(se, 3), ")"))
  )
}

compile_cross_trait_results <- function(pair_table, pheno_order) {
  rows <- rbindlist(lapply(seq_len(nrow(pair_table)), function(i) {
    as_result_row(pair_table$pheno1[[i]], pair_table$pheno2[[i]])
  }), fill = TRUE)

  if (!is.null(v2_thresholds)) {
    direct_n <- v2_thresholds[, .(phenotype, direct_median_n)]
    rows <- merge(
      rows,
      direct_n[, .(pheno1 = phenotype, pheno1_direct_median_n = direct_median_n)],
      by = "pheno1",
      all.x = TRUE,
      sort = FALSE
    )
    rows <- merge(
      rows,
      direct_n[, .(pheno2 = phenotype, pheno2_direct_median_n = direct_median_n)],
      by = "pheno2",
      all.x = TRUE,
      sort = FALSE
    )
    rows[, included_in_p_adjustment := !is.na(pheno1_direct_median_n) &
      !is.na(pheno2_direct_median_n) &
      pheno1_direct_median_n >= 5000 &
      pheno2_direct_median_n >= 5000]
  } else {
    rows[, `:=`(
      pheno1_direct_median_n = NA_real_,
      pheno2_direct_median_n = NA_real_,
      included_in_p_adjustment = !is.na(p)
    )]
  }
  setcolorder(rows, c(
    "pheno1", "pheno2", "direct_rg", "direct_rg_se", "pop_rg", "pop_rg_se",
    "rg_diff", "rg_diff_se", "p", "status", "error", "pheno1_direct_median_n",
    "pheno2_direct_median_n", "included_in_p_adjustment"
  ))

  rows[, log_p := fifelse(!is.na(p) & p > 0, -log10(p), NA_real_)]
  rows[, p_adj := NA_real_]
  ok <- which(!is.na(rows$p) & rows$included_in_p_adjustment)
  if (length(ok)) rows[ok, p_adj := p.adjust(p, method = "BH")]
  setorder(rows, -log_p, na.last = TRUE)

  numeric_out <- file.path(out_base, "cross_trait_results_numeric.tsv")
  fwrite(rows, numeric_out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  fwrite(rows, file.path(out_base, "cross_trait_results.txt"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

  formatted <- rows %>%
    mutate(
      pheno1 = format_phenotype(pheno1),
      pheno2 = format_phenotype(pheno2),
      direct_rg = format_est(direct_rg, direct_rg_se),
      pop_rg = format_est(pop_rg, pop_rg_se),
      rg_diff = format_est_or_value(rg_diff, rg_diff_se)
    ) %>%
    select(
      pheno1, pheno2, direct_rg, pop_rg, rg_diff, p, log_p, p_adj,
      included_in_p_adjustment, pheno1_direct_median_n, pheno2_direct_median_n,
      status, error
    )

  formatted_tsv <- file.path(out_base, "cross_trait_results.tsv")
  formatted_csv <- file.path(out_base, "cross_trait_results.csv")
  fwrite(as.data.table(formatted), formatted_tsv, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  fwrite(as.data.table(formatted), formatted_csv, sep = ",", quote = TRUE, row.names = FALSE, col.names = TRUE)

  matrix_values <- matrix(NA_character_, nrow = length(pheno_order), ncol = length(pheno_order), dimnames = list(pheno_order, pheno_order))
  diag(matrix_values) <- "1"
  success_rows <- rows[status == "success"]
  for (i in seq_len(nrow(success_rows))) {
    p1 <- success_rows$pheno1[[i]]
    p2 <- success_rows$pheno2[[i]]
    matrix_values[p1, p2] <- format_est(success_rows$direct_rg[[i]], success_rows$direct_rg_se[[i]])
    matrix_values[p2, p1] <- format_est(success_rows$pop_rg[[i]], success_rows$pop_rg_se[[i]])
  }
  matrix_dt <- as.data.table(matrix_values, keep.rownames = "phenotype")
  matrix_tsv <- file.path(out_base, "direct_population_rg_matrix.tsv")
  fwrite(matrix_dt, matrix_tsv, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

  if (requireNamespace("writexl", quietly = TRUE)) {
    cross_trait_xlsx <- file.path(out_base, "cross_trait_results.xlsx")
    writexl::write_xlsx(formatted, cross_trait_xlsx)
    formatter <- file.path(project_root, "scripts", "genomic_sem", "format_cross_trait_results_xlsx.py")
    python <- Sys.which("python3")
    if (nzchar(python) && file.exists(formatter)) {
      formatter_output <- system2(
        python,
        c(formatter, "--input", numeric_out, "--output", cross_trait_xlsx),
        stdout = TRUE,
        stderr = TRUE
      )
      formatter_status <- attr(formatter_output, "status")
      if (!is.null(formatter_status) && formatter_status != 0) {
        warning("Formal cross-trait XLSX formatter failed:\n", paste(formatter_output, collapse = "\n"))
      } else if (length(formatter_output)) {
        message(paste(formatter_output, collapse = "\n"))
      }
    } else {
      warning("Could not run formal cross-trait XLSX formatter; python3 or formatter script not found.")
    }
    writexl::write_xlsx(matrix_dt, file.path(out_base, "direct_population_rg_matrix.xlsx"))
  }

  message("Compiled results:")
  message("  ", numeric_out)
  message("  ", formatted_tsv)
  message("  ", formatted_csv)
  if (requireNamespace("writexl", quietly = TRUE)) {
    message("  ", file.path(out_base, "cross_trait_results.xlsx"))
    message("  ", file.path(out_base, "direct_population_rg_matrix.xlsx"))
  }
  message("  ", matrix_tsv)
  invisible(rows)
}

if (!compile_only) {
  for (i in seq_len(nrow(pairs))) {
    pheno1 <- pairs$pheno1[[i]]
    pheno2 <- pairs$pheno2[[i]]
    message("Starting pair ", i, "/", nrow(pairs), ": ", pheno1, " x ", pheno2)
    run_cross_trait_pair(pheno1, pheno2)
    message("Finished pair ", i, "/", nrow(pairs), ": ", pheno1, " x ", pheno2)
  }
}

compiled <- compile_cross_trait_results(pairs, phenotypes)
print(compiled)
