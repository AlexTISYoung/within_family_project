#!/usr/bin/env Rscript
# Independent checks of Laplace cluster scores and paired logistic PGS ratios.
suppressPackageStartupMessages(library(lme4))
suppressPackageStartupMessages(library(numDeriv))

arguments <- commandArgs(trailingOnly = TRUE)
get_argument <- function(name, default) {
  position <- match(name, arguments)
  if (is.na(position)) default else arguments[[position + 1L]]
}
script_argument <- grep("^--file=", commandArgs(), value = TRUE)[1]
script_path <- normalizePath(sub("^--file=", "", script_argument))
root <- dirname(dirname(dirname(script_path)))
source(file.path(root, "scripts/fpgs/logistic_direct_population_ratio.R"))
replicates <- as.integer(get_argument("--replicates", 1000L))
n_families <- as.integer(get_argument("--families", 400L))
seed <- as.integer(get_argument("--seed", 20260908L))
family_structure <- get_argument("--family-structure", "pairs")
random_sd <- as.numeric(get_argument("--random-sd", .8))
sibling_pairs <- as.integer(get_argument("--sibling-pairs", 29L))
out <- get_argument("--out", file.path(root, "processed/pgs_direct_population_ratio_20260908/logistic_simulations"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

generate_data <- function(n_families, parental_effect, random_sd = .8, structure = "pairs") {
  sizes <- if (structure == "pairs") rep(2L, n_families) else c(rep(2L, min(sibling_pairs, n_families)),
                                                             rep(1L, max(0L, n_families - sibling_pairs)))
  n <- sum(sizes)
  proband <- rep(rnorm(n_families), times = sizes) * sqrt(.5) + rnorm(n) * sqrt(.5)
  innovation <- rep(rnorm(n_families), times = sizes) * sqrt(.5) + rnorm(n) * sqrt(.5)
  parental <- .65 * proband + innovation
  intercept <- rep(rnorm(n_families, sd = random_sd), times = sizes)
  y <- rbinom(n, 1L, plogis(-.5 + .6 * proband + parental_effect * parental + intercept))
  data.frame(y = y, proband = proband, parental = parental,
             family = factor(rep(seq_len(n_families), times = sizes)))
}

fit_pair <- function(data) {
  fit_one <- function(formula) {
    control <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000L), tolPwrss = 1e-9,
                            check.conv.singular = "ignore")
    tryCatch(glmer(formula, data = data, family = binomial(), nAGQ = 1L, control = control),
      error = function(error) {
        control <- glmerControl(optimizer = "Nelder_Mead", optCtrl = list(maxfun = 100000L),
                                tolPwrss = 1e-9, check.conv.singular = "ignore")
        glmer(formula, data = data, family = binomial(), nAGQ = 1L, control = control)
      })
  }
  list(population = fit_one(y ~ proband + (1 | family)),
       direct = fit_one(y ~ proband + parental + (1 | family)))
}

set.seed(seed)
example <- generate_data(300L, .4)
pair <- fit_pair(example)
numerical_checks <- list()
for (name in names(pair)) {
  fit <- pair[[name]]
  parameters <- c(getME(fit, "theta"), fixef(fit))
  X <- getME(fit, "X")
  y <- getME(fit, "y")
  family <- as.integer(getME(fit, "flist")[[1L]])
  loglik <- function(par) sum(laplace_family_loglik(par, X, y, family))
  likelihood_difference <- loglik(parameters) - as.numeric(logLik(fit))
  hessian <- numDeriv::hessian(function(par) -loglik(par), parameters)
  lme4_hessian <- fit@optinfo$derivs$Hessian / 2
  relative_hessian_error <- max(abs(hessian - lme4_hessian)) / max(abs(lme4_hessian))
  score <- numDeriv::grad(loglik, parameters)
  max_scaled_score <- max(abs(score) / sqrt(diag(hessian)))
  family_scores <- numDeriv::jacobian(function(par) laplace_family_loglik(par, X, y, family), parameters)
  family_scores <- sweep(family_scores, 2L, colMeans(family_scores), FUN = "-")
  expected_influence <- as.vector(family_scores %*% solve(hessian)[, match("proband", colnames(X)) + 1L])
  implementation_influence <- logistic_family_influence(fit, "proband")$influence
  influence_difference <- max(abs(expected_influence - implementation_influence))
  passed <- abs(likelihood_difference) < 1e-5 && relative_hessian_error < .005 &&
    max_scaled_score < .005 && influence_difference < 1e-6
  numerical_checks[[name]] <- data.frame(check = paste0(name, "_interior_laplace"),
    likelihood_difference = likelihood_difference, relative_hessian_error = relative_hessian_error,
    max_scaled_score = max_scaled_score, max_influence_difference = influence_difference, passed = passed)
}

# At zero random-effect variance the family likelihood is exactly ordinary
# logistic likelihood and the cluster influence agrees with the GLM sandwich.
set.seed(seed + 1L)
boundary_data <- data.frame(y = rep(c(0L, 1L), 100L),
                            family = factor(rep(seq_len(100L), each = 2L)))
boundary_data$proband <- .5 * (2 * boundary_data$y - 1) + rnorm(nrow(boundary_data))
boundary_fit <- glmer(y ~ proband + (1 | family), data = boundary_data,
  family = binomial(), nAGQ = 1L,
  control = glmerControl(optimizer = "bobyqa", tolPwrss = 1e-9, check.conv.singular = "ignore"))
stopifnot(getME(boundary_fit, "theta") < 1e-5)
X <- getME(boundary_fit, "X")
y <- getME(boundary_fit, "y")
family <- as.integer(boundary_data$family)
parameters <- c(0, fixef(boundary_fit))
eta <- as.vector(X %*% fixef(boundary_fit))
probability <- plogis(eta)
glm_loglik <- sum(dbinom(y, 1L, probability, log = TRUE))
likelihood_difference <- sum(laplace_family_loglik(parameters, X, y, family)) - glm_loglik
family_score <- rowsum(X * (y - probability), family, reorder = FALSE)
bread <- crossprod(X, X * (probability * (1 - probability)))
glm_influence <- as.vector(family_score %*% solve(bread)[, "proband"])
boundary_result <- logistic_family_influence(boundary_fit, "proband")
influence_difference <- max(abs(boundary_result$influence - glm_influence))
numerical_checks$boundary <- data.frame(check = "zero_variance_glm_limit",
  likelihood_difference = likelihood_difference, relative_hessian_error = NA_real_,
  max_scaled_score = NA_real_, max_influence_difference = influence_difference,
  passed = abs(likelihood_difference) < 1e-10 && influence_difference < 1e-5)
checks <- do.call(rbind, numerical_checks)
write.table(checks, file.path(out, "numerical_checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(checks, row.names = FALSE)
if (!all(checks$passed)) stop("Logistic likelihood, Hessian, or GLM-limit checks failed")

ratio_result <- logistic_direct_population_ratio(pair$population, pair$direct)
gradient <- c(1 / ratio_result$ratio$population,
              -ratio_result$ratio$direct / ratio_result$ratio$population^2)
covariance_delta_se <- sqrt(as.numeric(t(gradient) %*% ratio_result$joint_vcov %*% gradient))
scaled_data <- example
scaled_data$proband <- 2 * scaled_data$proband
scaled_direct <- fit_pair(scaled_data)$direct
scale_rejection <- tryCatch({
  logistic_direct_population_ratio(pair$population, scaled_direct)
  FALSE
}, error = function(error) grepl("proband|score|scale|same observations", conditionMessage(error), ignore.case = TRUE))
non_laplace <- glmer(y ~ proband + (1 | family), data = example,
                    family = binomial(), nAGQ = 0L)
quadrature_rejection <- tryCatch({
  logistic_family_influence(non_laplace, "proband")
  FALSE
}, error = function(error) grepl("nAGQ", conditionMessage(error)))
guard_checks <- data.frame(check = c("influence_delta_equals_covariance_delta", "reject_changed_score_scale", "reject_non_laplace_fit"),
                           passed = c(abs(covariance_delta_se - ratio_result$ratio$se) < 1e-10,
                                      scale_rejection, quadrature_rejection))
write.table(guard_checks, file.path(out, "guard_checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(guard_checks, row.names = FALSE)
if (!all(guard_checks$passed)) stop("Logistic ratio covariance or model guards failed")
if ("--checks-only" %in% arguments) quit(status = 0L)

all_rows <- list()
summaries <- list()
scenarios <- c(no_parental_effect = 0, parental_effect = .5)
for (scenario in names(scenarios)) {
  set.seed(seed + match(scenario, names(scenarios)) * 100L)
  records <- vector("list", replicates)
  for (replicate in seq_len(replicates)) {
    data <- generate_data(n_families, scenarios[[scenario]], random_sd = random_sd,
                           structure = family_structure)
    record <- tryCatch({
      fits <- fit_pair(data)
      result <- logistic_direct_population_ratio(fits$population, fits$direct)
      row <- result$ratio
      row$scenario <- scenario
      row$replicate <- replicate
      row$boundary <- any(result$diagnostics$boundary)
      row
    }, error = function(error) {
      write(paste(scenario, replicate, conditionMessage(error), sep = "\t"),
            file.path(out, "failures.tsv"), append = TRUE)
      NULL
    })
    records[[replicate]] <- record
    if (replicate %% 100L == 0L) {
      cat(scenario, replicate, "of", replicates, "\n")
      flush.console()
    }
  }
  rows <- do.call(rbind, records)
  valid <- is.finite(rows$ratio) & is.finite(rows$se) & rows$se > 0
  rows <- rows[valid, ]
  truth <- if (scenario == "no_parental_effect") 1 else mean(rows$ratio)
  empirical_sd <- sd(rows$ratio)
  rms_se <- sqrt(mean(rows$se^2))
  empirical_covariance <- cov(rows$direct, rows$population)
  coverage <- mean(abs(rows$ratio - truth) <= 1.96 * rows$se)
  summary <- data.frame(scenario = scenario, requested_replicates = replicates,
    valid_replicates = nrow(rows), n_families = n_families,
    family_structure = family_structure, true_random_sd = random_sd,
    ratio_center = truth, center_kind = if (scenario == "no_parental_effect") "known_truth" else "empirical_mean",
    mean_ratio = mean(rows$ratio), empirical_ratio_sd = empirical_sd,
    rms_delta_se = rms_se, se_to_empirical_sd = rms_se / empirical_sd,
    coverage_95 = coverage, empirical_cross_covariance = empirical_covariance,
    mean_estimated_cross_covariance = mean(rows$covariance),
    covariance_to_empirical = mean(rows$covariance) / empirical_covariance,
    direct_se_to_sd = sqrt(mean(rows$direct_se^2)) / sd(rows$direct),
    population_se_to_sd = sqrt(mean(rows$population_se^2)) / sd(rows$population),
    boundary_fraction = mean(rows$boundary))
  summary$passed <- nrow(rows) >= .98 * replicates &&
    summary$se_to_empirical_sd > .85 && summary$se_to_empirical_sd < 1.15 &&
    coverage > .92 && coverage < .98 &&
    summary$covariance_to_empirical > .75 && summary$covariance_to_empirical < 1.25
  summaries[[scenario]] <- summary
  all_rows[[scenario]] <- rows
  print(summary, row.names = FALSE)
  write.table(do.call(rbind, summaries), file.path(out, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(do.call(rbind, all_rows), file.path(out, "replicates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
writeLines(c("Paired logistic random-intercept models with Laplace (nAGQ=1) fits.",
 "Each replicate redraws correlated proband/parental scores, family intercepts, and binary outcomes.",
 "No-parental-effect ratio has known truth 1. With parental effects, logistic noncollapsibility",
 "makes the reduced model misspecified; coverage is centered on the empirical replicate mean",
 "and checks SE calibration, not coverage of a prespecified population estimand.",
 paste("Seed", seed, "replicates per scenario", replicates, "families", n_families,
       "family structure", family_structure, "random SD", random_sd)),
 file.path(out, "README.txt"))
if (!all(vapply(summaries, function(x) x$passed, logical(1)))) {
  stop("Logistic simulation calibration failed; inspect summary.tsv")
}
