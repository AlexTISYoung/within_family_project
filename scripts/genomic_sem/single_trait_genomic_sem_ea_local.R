#!/usr/bin/env Rscript

## ---------------------------------------------------------------------
## description: run EA single-trait GenomicSEM locally using meta_v2
## ---------------------------------------------------------------------

script_path <- sub("^--file=", "", commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1])
if (is.na(script_path)) {
  script_path <- "scripts/genomic_sem/single_trait_genomic_sem_ea_local.R"
}
script_path <- normalizePath(script_path, mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)

args <- commandArgs(trailingOnly = TRUE)
check_only <- "--check-files" %in% args
force_munge <- "--force-munge" %in% args

home <- Sys.getenv("HOME")
default_meta <- file.path(home, "Dropbox", "Within-Family Project", "meta_v2", "ea_meta_v2.sumstats.gz")

meta_ss <- Sys.getenv("EA_META_V2_SUMSTATS", unset = default_meta)
ref_dir <- Sys.getenv("GENOMIC_SEM_REF_DIR", unset = file.path(project_root, "data", "genomic_sem"))
outpath <- Sys.getenv("GENOMIC_SEM_OUT_DIR", unset = file.path(project_root, "processed", "genomic_sem_local", "ea"))

hm3 <- file.path(ref_dir, "PH3_Reference", "w_hm3.snplist")
ldsc <- file.path(ref_dir, "ld_ref_panel", "eur_w_ld_chr")
ref_ss <- file.path(ref_dir, "reference_samples", "ea_ref", "ea_ref.sumstats.gz")

required_files <- c(
  meta_v2_sumstats = meta_ss,
  hm3_snplist = hm3,
  ea_reference_sumstats = ref_ss
)

required_dirs <- c(
  ldsc_reference_dir = ldsc
)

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

message("EA meta_v2 sumstats: ", meta_ss)
message("Reference dir: ", ref_dir)
message("Output dir: ", outpath)

if (check_only) {
  message("All required local inputs are present.")
  quit(status = 0)
}

required_packages <- c("GenomicSEM", "data.table", "dplyr", "stringr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop(
    "Missing R package(s): ", paste(missing_packages, collapse = ", "),
    "\nInstall them before running this script. GenomicSEM is commonly installed from GitHub."
  )
}

suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
  library(dplyr)
  library(stringr)
})

dir.create(outpath, recursive = TRUE, showWarnings = FALSE)
ldsc <- paste0(normalizePath(ldsc, mustWork = TRUE), .Platform$file.sep)

munge_ea_meta_v2 <- function(meta_file, out_dir, hm3_file, force = FALSE) {
  direct_out <- file.path(out_dir, "direct.sumstats.gz")
  population_out <- file.path(out_dir, "population.sumstats.gz")
  if (!force && file.exists(direct_out) && file.exists(population_out)) {
    message("Using existing munged files:")
    message("  ", direct_out)
    message("  ", population_out)
    return(invisible(c(direct = direct_out, population = population_out)))
  }

  message("Reading EA meta_v2 sumstats and creating GenomicSEM inputs.")
  meta <- fread(meta_file)
  needed <- c("SNP", "A1", "A2", "direct_N", "direct_Z", "direct_P",
              "population_N", "population_Z", "population_P")
  missing <- setdiff(needed, names(meta))
  if (length(missing)) {
    stop("EA meta_v2 file is missing required column(s): ", paste(missing, collapse = ", "))
  }

  direct_temp <- file.path(out_dir, "directmunged_temp.sumstats")
  population_temp <- file.path(out_dir, "populationmunged_temp.sumstats")

  direct <- meta %>%
    select(SNP, A1, A2, direct_N, direct_Z, direct_P) %>%
    rename(N = direct_N, effect = direct_Z, P = direct_P)
  fwrite(direct, direct_temp, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA")
  rm(direct)

  population <- meta %>%
    select(SNP, A1, A2, population_N, population_Z, population_P) %>%
    rename(N = population_N, effect = population_Z, P = population_P)
  fwrite(population, population_temp, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA")
  rm(population, meta)
  gc()

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(out_dir)
  munge(files = c(direct_temp, population_temp), hm3 = hm3_file, trait.names = c("direct", "population"))

  unlink(c(direct_temp, population_temp))
  invisible(c(direct = direct_out, population = population_out))
}

get_h2_results <- function(ldsc_output, logfile, outfile, ref = TRUE) {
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
  cov <- if (ref) ldsc_output$V[4, 1] else ldsc_output$V[3, 1]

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

munged <- munge_ea_meta_v2(meta_ss, outpath, hm3, force = force_munge)

traits <- c(unname(munged[["direct"]]), unname(munged[["population"]]), ref_ss)
trait_names <- c("ea_direct", "ea_pop", "reference")

old_wd <- getwd()
on.exit(setwd(old_wd), add = TRUE)
setwd(outpath)

message("Running GenomicSEM LDSC for EA.")
LDSCoutput <- ldsc(
  traits = traits,
  sample.prev = rep(NA, length(traits)),
  population.prev = rep(NA, length(traits)),
  ld = ldsc,
  wld = ldsc,
  trait.names = trait_names,
  ldsc.log = "ea"
)

save(LDSCoutput, file = file.path(outpath, "LDSCoutput_ea.RData"))
h2_results <- get_h2_results(
  ldsc_output = LDSCoutput,
  logfile = file.path(outpath, "ea_ldsc.log"),
  outfile = file.path(outpath, "h2_results_ea.txt"),
  ref = TRUE
)

message("Wrote:")
message("  ", file.path(outpath, "LDSCoutput_ea.RData"))
message("  ", file.path(outpath, "ea_ldsc.log"))
message("  ", file.path(outpath, "h2_results_ea.txt"))
print(h2_results)
