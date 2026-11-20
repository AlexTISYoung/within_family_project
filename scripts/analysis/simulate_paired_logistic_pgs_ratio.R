#!/usr/bin/env Rscript
# Supplementary Note 6.5 paired logistic null calibration.
suppressPackageStartupMessages(library(lme4))
# Preserve the submitted seed and initial 800-family numerical example before
# the 100 null simulations; both consume the same RNG stream as the original.
script_path <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))
root <- dirname(dirname(dirname(script_path)))
args <- commandArgs(trailingOnly = TRUE)
checks_only <- "--checks-only" %in% args
args <- args[args != "--checks-only"]
if (any(args %in% c("--help", "-h"))) {
    cat("Usage: simulate_paired_logistic_pgs_ratio.R [--replicates 100] [--families 500] [--seed 927] [--output DIR] [--checks-only]\n")
    quit(status = 0L)
}
options <- list(replicates = "100", families = "500", seed = "927",
                output = file.path(root, "results/manuscript/pgi/calibration/paired_logistic"))
if (length(args) %% 2L) stop("Options require a value")
for (i in if (length(args)) seq.int(1L, length(args), by = 2L) else integer()) {
    name <- sub("^--", "", args[i])
    if (!startsWith(args[i], "--") || !name %in% names(options)) stop("Unknown option: ", args[i])
    options[[name]] <- args[i + 1L]
}
for (name in c("replicates", "families", "seed")) {
    options[[name]] <- as.integer(options[[name]])
    if (!is.finite(options[[name]]) || options[[name]] < 1L) stop("Invalid --", name)
}
source(file.path(root, "scripts/fpgs/logistic_direct_population_ratio.R"))
source(file.path(root, "scripts/fpgs/compare_logistic_pgs_ratios.R"))
set.seed(options$seed)
control <- glmerControl(optimizer = "bobyqa", tolPwrss = 1e-9,
                        optCtrl = list(maxfun = 200000), calc.derivs = TRUE)
simulate_data <- function(families = 500L) {
    n <- 2L * families
    d <- data.frame(FID = factor(rep(seq_len(families), each = 2L)))
    father_1 <- rnorm(families)
    mother_1 <- rnorm(families)
    father_2 <- 0.8 * father_1 + 0.6 * rnorm(families)
    mother_2 <- 0.8 * mother_1 + 0.6 * rnorm(families)
    segregation_1 <- rnorm(n, sd = sqrt(0.5))
    segregation_2 <- 0.8 * segregation_1 + 0.6 * rnorm(n, sd = sqrt(0.5))
    d$paternal_1 <- rep(father_1, each = 2L)
    d$maternal_1 <- rep(mother_1, each = 2L)
    d$paternal_2 <- rep(father_2, each = 2L)
    d$maternal_2 <- rep(mother_2, each = 2L)
    d$proband_1 <- 0.5 * (d$paternal_1 + d$maternal_1) + segregation_1
    d$proband_2 <- 0.5 * (d$paternal_2 + d$maternal_2) + segregation_2
    d$y <- rbinom(n, 1, plogis(-0.4 + 0.4 * (d$proband_1 + d$proband_2) +
        0.1 * (d$paternal_1 + d$paternal_2 + d$maternal_1 + d$maternal_2) +
        rep(rnorm(families, sd = 0.5), each = 2L)))
    d
}
fit_data <- function(d) {
    fits <- list()
    for (index in 1:2) {
        current <- d
        for (score in c("proband", "paternal", "maternal")) current[[score]] <- current[[paste0(score, "_", index)]]
        fits[[paste0(index, "_1")]] <- suppressMessages(fit_comparison_glmm(
            y ~ proband + (1 | FID), current, paste(index, "1"), 200000))
        fits[[paste0(index, "_2")]] <- suppressMessages(fit_comparison_glmm(
            y ~ proband + paternal + maternal + (1 | FID), current, paste(index, "2"), 200000))
    }
    fits
}
fits <- fit_data(simulate_data(800L))
result <- do.call(compare_logistic_ratio_models, unname(fits))
b <- unname(result$estimates)
J <- numDeriv::jacobian(function(values) c(values[1] / values[2], values[3] / values[4]), b)
expected <- J %*% result$coefficient_vcov %*% t(J)
stopifnot(max(abs(expected - result$ratio_vcov)) < 1e-9,
          abs(result$comparison$se_difference^2 - sum(expected * outer(c(1,-1), c(1,-1)))) < 1e-9)
parts <- lapply(fits[c(2,1,4,3)], logistic_family_influence)
IF <- vapply(parts, function(part) part$influence, numeric(length(parts[[1]]$influence)))
manual_ratio_if <- IF %*% t(J)
manual_difference_se <- sqrt(sum((manual_ratio_if[, 1] - manual_ratio_if[, 2])^2) * nrow(IF) / (nrow(IF) - 1))
stopifnot(abs(manual_difference_se - result$comparison$se_difference) < 1e-9)
identical_result <- compare_logistic_ratio_models(fits[[1]], fits[[2]], fits[[1]], fits[[2]])
stopifnot(identical_result$comparison$difference == 0,
          identical_result$comparison$se_difference == 0,
          identical_result$comparison$z == 0, identical_result$comparison$p == .5,
          grepl("identical_ratio_estimators", identical_result$comparison$status))
swapped <- compare_logistic_ratio_models(fits[[3]], fits[[4]], fits[[1]], fits[[2]])
stopifnot(abs(swapped$comparison$difference + result$comparison$difference) < 1e-12,
          abs(swapped$comparison$se_difference - result$comparison$se_difference) < 1e-12,
          abs(swapped$comparison$p + result$comparison$p - 1) < 1e-12,
          abs(result$comparison$p - pnorm(result$comparison$z, lower.tail = FALSE)) < 1e-12)
out <- options$output
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.table(result$comparison, file.path(out, "logistic_numerical_example.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("Numerical Jacobian, manual family influence, identical-score, and swapped-score checks passed\n")
if (checks_only) quit(status = 0L)
rows <- list()
failures <- list()
for (replicate in seq_len(options$replicates)) {
    value <- tryCatch({
        fitted <- fit_data(simulate_data(options$families))
        do.call(compare_logistic_ratio_models, unname(fitted))$comparison
    }, error = function(error) error)
    if (inherits(value, "error")) {
        failures[[length(failures) + 1L]] <- data.frame(replicate = replicate, error = conditionMessage(value))
    } else {
        rows[[length(rows) + 1L]] <- cbind(replicate = replicate, value)
    }
    if (replicate %% 20L == 0L) cat("Completed", replicate, "replicates\n")
}
rows <- do.call(rbind, rows)
if (is.null(rows) || nrow(rows) < 2L) stop("Fewer than two valid null simulations")
# Note 6.5 calibrates two-sided null rejection, unlike Note 6.4 empirical tests.
rows$p_two_sided <- 2 * pnorm(abs(rows$z), lower.tail = FALSE)
summary <- data.frame(requested = options$replicates, successful = nrow(rows), true_difference = 0,
    mean_difference = mean(rows$difference), empirical_sd = sd(rows$difference),
    rms_se = sqrt(mean(rows$se_difference^2)),
    coverage_95 = mean(abs(rows$difference) <= 1.96 * rows$se_difference),
    rejection_05 = mean(rows$p_two_sided < 0.05))
summary$se_to_empirical_sd <- summary$rms_se / summary$empirical_sd
print(summary)
write.table(rows, file.path(out, "logistic_comparison_simulations.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(summary, file.path(out, "logistic_comparison_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
if (length(failures)) write.table(do.call(rbind, failures), file.path(out, "logistic_comparison_failures.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
capture.output(sessionInfo(), file = file.path(out, "logistic_sessionInfo.txt"))
if (options$replicates >= 100L) stopifnot(nrow(rows) >= .95 * options$replicates, summary$se_to_empirical_sd > 0.75,
          summary$se_to_empirical_sd < 1.25, summary$coverage_95 >= 0.85)
write.table(data.frame(seed = options$seed, families = options$families, replicates = options$replicates),
    file.path(out, "simulation_parameters.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("Logistic ratio comparison validation completed\n")
