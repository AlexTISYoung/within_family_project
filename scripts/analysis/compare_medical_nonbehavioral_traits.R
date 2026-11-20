#!/usr/bin/env Rscript
# Reproduce the medical/non-behavioural comparison reported in the Discussion.
required <- c("readxl", "readr", "dplyr", "writexl")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: compare_medical_nonbehavioral_traits.R SUBMITTED_XLSX OUTPUT_DIR")
input_path <- normalizePath(args[1], mustWork = TRUE)
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
canonical_name <- function(x) dplyr::recode(trimws(x),
  "Educational Attainment" = "Educational attainment", "EA" = "Educational attainment",
  "Age-at-menarche" = "Age at menarche", "BPS" = "Blood pressure (systolic)",
  "BPD" = "Blood pressure (diastolic)", "HDL" = "HDL cholesterol",
  "Non-HDL" = "Non-HDL cholesterol", "Income" = "Individual income", "Individual Income" = "Individual income",
  "Drinks-per-week" = "Drinks per week")
medical_traits <- c("BMI", "Blood pressure (systolic)", "Blood pressure (diastolic)",
  "HDL cholesterol", "Non-HDL cholesterol", "Hypertension", "Asthma", "COPD",
  "FEV1", "Eczema", "Allergic rhinitis", "Migraine", "Myopia")
raw <- suppressMessages(readxl::read_excel(input_path, sheet="Supplementary Table 4",
  col_names=FALSE, na=c("", "NA", "NaN")))
expected <- c(`3`="Direct", `19`="singular", `20`="r(δ,β)", `22`="r(δ,α)")
for (j in names(expected)) if (!identical(trimws(as.character(raw[[as.integer(j)]][2])), expected[[j]]))
  stop("Expected submitted November 20 Table 4 layout at column ", j)
num <- function(j) suppressWarnings(as.numeric(raw[[j]][-(1:2)]))
data <- tibble(phenotype=canonical_name(as.character(raw[[1]][-(1:2)])),
  n_eff_direct=num(3), singular=tolower(trimws(as.character(raw[[19]][-(1:2)]))),
  dge_population_correlation=num(20), dge_population_correlation_se=num(21),
  dge_ntc_correlation=num(22), dge_ntc_correlation_se=num(23),
  rms_population_dge=num(24), rms_population_dge_se=num(25)) %>%
  filter(!is.na(phenotype), is.finite(n_eff_direct)) %>%
  mutate(group=if_else(phenotype %in% medical_traits, "Medical non-behavioural", "Other"),
    eligible=n_eff_direct >= 5000, coherent_eligible=eligible & singular == "no")
stopifnot(nrow(data)==34L, !anyDuplicated(data$phenotype), sum(data$eligible)==32L,
  sum(data$coherent_eligible)==24L, all(medical_traits %in% data$phenotype))
coherent <- filter(data, coherent_eligible)
specs <- tibble::tribble(~metric, ~null, ~alternative,
  "dge_population_correlation", 1, "less", "dge_ntc_correlation", 0, "two.sided",
  "rms_population_dge", 1, "two.sided")
tests <- bind_rows(lapply(seq_len(nrow(specs)), function(i) {
  metric <- specs$metric[i]; estimate <- coherent[[metric]]; se <- coherent[[paste0(metric,"_se")]]
  if (any(!is.finite(estimate) | !is.finite(se) | se <= 0)) stop("Invalid eligible ",metric," estimate")
  z <- (estimate-specs$null[i])/se
  p <- if (specs$alternative[i]=="less") pnorm(z) else 2*pnorm(-abs(z))
  tibble(phenotype=coherent$phenotype, group=coherent$group, metric, estimate, se, z, p,
    q_bh=p.adjust(p,"BH"), significant=p.adjust(p,"BH") < .05,
    absolute_departure=abs(estimate-specs$null[i]))
}))
summary <- tests %>% group_by(group,metric) %>% summarise(n_testable=n(),
  n_significant=sum(significant), median_estimate=median(estimate),
  median_absolute_departure=median(absolute_departure), .groups="drop")
# Table 7 already incorporates the covariance-aware GenomicSEM h2 tests and
# BH adjustment across the 32 eligible phenotypes. Do not recompute within groups.
h2_raw <- readxl::read_excel(input_path,sheet="Supplementary Table 7")
h2 <- h2_raw %>% mutate(phenotype=canonical_name(Phenotype)) %>%
  inner_join(select(filter(data,eligible),phenotype,group),by="phenotype") %>%
  transmute(phenotype,group,z=Z,p=`p-value`,q_bh=`Adjusted p-value`,significant=q_bh<.05)
stopifnot(nrow(h2)==32L,!anyDuplicated(h2$phenotype),all(is.finite(h2$q_bh)))
h2_summary <- h2 %>% group_by(group) %>% summarise(n_testable=n(),n_significant=sum(significant),
  significant_phenotypes=paste(phenotype[significant],collapse="; "),.groups="drop")
# Table 9 uses all 496 eligible trait pairs as one BH family.
rg_raw <- readxl::read_excel(input_path,sheet="Supplementary Table 9",skip=1)
rg <- rg_raw %>% transmute(phenotype1=canonical_name(`Phenotype 1`),
  phenotype2=canonical_name(`Phenotype 2`),p=`p-value`,q_bh=`Adjusted p-value`) %>%
  filter(phenotype1 %in% data$phenotype[data$eligible],phenotype2 %in% data$phenotype[data$eligible]) %>%
  mutate(medical_count=as.integer(phenotype1 %in% medical_traits)+as.integer(phenotype2 %in% medical_traits),
    group=c("Other with other","Mixed categories","Medical with medical")[medical_count+1L],
    significant=q_bh<.05)
stopifnot(nrow(rg)==496L,all(is.finite(rg$q_bh)))
rg_summary <- rg %>% group_by(group) %>% summarise(n_testable=n(),n_significant=sum(significant),.groups="drop")
notes <- tibble(Item=c("Source","Coherent test eligibility","Multiple testing","Classification"),
  Description=c(basename(input_path),
    "Median DGE effective N >= 5000 and nonsingular DGE-average-NTC covariance: 24 traits.",
    "BH across all 24 eligible traits separately for each coherent metric; published GenomicSEM adjusted P values across 32 h2 tests and 496 genetic-correlation tests. No within-category correction.",
    "Thirteen medical non-behavioural traits specified in the submitted Discussion; no alternative classifications."))
outputs <- list(phenotype_classification=data,phenotype_tests=tests,group_summary=summary,
  heritability_tests=h2,heritability_group_summary=h2_summary,genetic_correlation_tests=rg,
  genetic_correlation_group_summary=rg_summary)
for (name in names(outputs)) readr::write_tsv(outputs[[name]],file.path(out_dir,paste0(name,".tsv")),na="NA")
writexl::write_xlsx(list(`Coherent group summary`=summary,`Heritability groups`=h2_summary,
  `Genetic correlation groups`=rg_summary,`Phenotype classification`=data,
  `Coherent tests`=tests,`Heritability tests`=h2,`Genetic correlation tests`=rg,Notes=notes),
  file.path(out_dir,"Medical_nonbehavioural_comparison.xlsx"))
print(summary,n=20); print(h2_summary); print(rg_summary)
