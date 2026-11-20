#!/usr/bin/env Rscript
# Compare direct/population effect ratios of two PGIs measured in the same people.
# Only aggregate model coefficients, covariances, diagnostics, and tests are saved.

compare_logistic_ratio_models <- function(direct_weight_1, direct_weight_2,
                                          population_weight_1, population_weight_2,
                                          term = "proband") {
    fits <- list(
        direct_weight_direct = direct_weight_2,
        direct_weight_population = direct_weight_1,
        population_weight_direct = population_weight_2,
        population_weight_population = population_weight_1
    )
    parts <- lapply(fits, logistic_family_influence, term = term)
    reference <- parts[[1L]]
    for (part in parts[-1L]) {
        if (!identical(reference$row_names, part$row_names) ||
            !identical(reference$response, part$response) ||
            !identical(reference$groups, part$groups)) {
            stop("All four models must use the same observations and families")
        }
    }
    for (indices in list(c(1L, 2L), c(3L, 4L))) {
        if (!identical(as.numeric(lme4::getME(fits[[indices[1L]]], "X")[, term]),
                       as.numeric(lme4::getME(fits[[indices[2L]]], "X")[, term]))) {
            stop("Each PGI must have identical scaling in its two models")
        }
    }
    family_ids <- names(reference$influence)
    influence <- vapply(parts, function(part) {
        if (!setequal(family_ids, names(part$influence))) {
            stop("The fitted models have different family sets")
        }
        part$influence[family_ids]
    }, numeric(length(family_ids)))
    estimates <- vapply(parts, function(part) part$estimate, numeric(1))
    n_clusters <- length(family_ids)
    correction <- n_clusters / (n_clusters - 1)
    coefficient_vcov <- crossprod(influence) * correction
    ratio_names <- c("direct_weight", "population_weight")
    ratios <- setNames(rep(NA_real_, 2L), ratio_names)
    jacobian <- matrix(0, 2L, 4L, dimnames = list(ratio_names, names(parts)))
    status <- character()
    for (index in 1:2) {
        numerator <- 2L * index - 1L
        denominator <- 2L * index
        if (estimates[[denominator]] == 0) {
            status <- c(status, paste0("zero_population_effect_", ratio_names[[index]]))
            jacobian[index, ] <- NA_real_
            next
        }
        ratios[[index]] <- estimates[[numerator]] / estimates[[denominator]]
        jacobian[index, numerator] <- 1 / estimates[[denominator]]
        jacobian[index, denominator] <- -ratios[[index]] / estimates[[denominator]]
        if (abs(estimates[[denominator]]) < 1.96 * sqrt(coefficient_vcov[denominator, denominator])) {
            status <- c(status, paste0("weak_population_effect_", ratio_names[[index]]))
        }
    }
    # Retaining the family influences makes both covariance propagation and the
    # final difference variance positive semidefinite without cancellation.
    ratio_influence <- influence %*% t(jacobian)
    ratio_vcov <- crossprod(ratio_influence) * correction
    ratio_ses <- sqrt(diag(ratio_vcov))
    difference <- ratios[[1L]] - ratios[[2L]]
    difference_se <- sqrt(sum((ratio_influence[, 1L] - ratio_influence[, 2L])^2) * correction)
    if (is.finite(difference_se) && difference_se > 0) {
        z <- difference / difference_se
        p <- pnorm(z, lower.tail = FALSE)
    } else if (is.finite(difference_se) && difference_se == 0 && difference == 0) {
        z <- 0
        p <- .5
        status <- c(status, "identical_ratio_estimators")
    } else {
        z <- p <- NA_real_
        if (is.finite(difference_se) && difference_se == 0) {
            status <- c(status, "zero_variance_difference")
        }
    }
    correlation <- if (all(is.finite(ratio_ses)) && all(ratio_ses > 0)) {
        ratio_vcov[1L, 2L] / prod(ratio_ses)
    } else NA_real_
    diagnostics <- do.call(rbind, lapply(seq_along(parts), function(index) {
        cbind(model = names(parts)[[index]], parts[[index]]$diagnostics,
              sandwich_se = sqrt(coefficient_vcov[index, index]),
              optimizer = paste(fits[[index]]@optinfo$optimizer, collapse = "+"))
    }))
    list(
        comparison = data.frame(
            sample_n = reference$n,
            ratio_dge = ratios[[1L]],
            ratio_population = ratios[[2L]],
            ratio_dge_se = ratio_ses[[1L]],
            ratio_population_se = ratio_ses[[2L]],
            ratio_covariance = ratio_vcov[1L, 2L],
            ratio_correlation = correlation,
            difference = difference,
            se_difference = difference_se,
            z = z,
            p = p,
            n_clusters = n_clusters,
            status = if (length(status)) paste(status, collapse = ";") else "ok",
            method = paste0("Delta method; four-model stacked family-cluster sandwich ",
                "of Laplace scores including random-intercept SD; G/(G-1) correction"),
            stringsAsFactors = FALSE
        ),
        coefficient_vcov = coefficient_vcov,
        ratio_vcov = ratio_vcov,
        estimates = estimates,
        diagnostics = diagnostics
    )
}


read_comparison_input <- function(path, required) {
    data <- read.table(path, header = TRUE, stringsAsFactors = FALSE,
                       check.names = FALSE, comment.char = "", quote = "",
                       na.strings = c("NA", "NaN", ""), colClasses = "character")
    missing <- setdiff(required, names(data))
    if (length(missing)) stop("Missing required columns in ", path, ": ", paste(missing, collapse = ", "))
    data <- data[, required, drop = FALSE]
    if (anyNA(data$IID) || anyDuplicated(data$IID)) {
        stop("Each input must have unique nonmissing individual IDs: ", path)
    }
    data
}


prepare_comparison_data <- function(pgs_direct, pgs_population, phenofile, covar, phenoname) {
    score_columns <- c("proband", "paternal", "maternal")
    covariate_names <- c("age", "sex", "agesex", "V1", "V2")
    direct <- read_comparison_input(pgs_direct, c("FID", "IID", score_columns))
    population <- read_comparison_input(pgs_population, c("FID", "IID", score_columns))
    names(direct)[match(score_columns, names(direct))] <- paste0("direct_", score_columns)
    names(population)[match(score_columns, names(population))] <- paste0("population_", score_columns)
    analysis <- merge(direct, population, by = "IID", suffixes = c("_direct", "_population"), sort = FALSE)
    if (anyNA(analysis$FID_direct) || anyNA(analysis$FID_population) ||
        any(analysis$FID_direct != analysis$FID_population)) {
        stop("The score inputs disagree on family membership")
    }
    analysis$FID <- analysis$FID_direct
    analysis$FID_direct <- analysis$FID_population <- NULL
    phenotype <- read_comparison_input(phenofile, c("IID", phenoname))
    names(phenotype)[2L] <- "phenotype"
    covariates <- read_comparison_input(covar, c("IID", covariate_names))
    analysis <- merge(analysis, phenotype, by = "IID", sort = FALSE)
    analysis <- merge(analysis, covariates, by = "IID", sort = FALSE)
    numeric_columns <- c("phenotype", paste0("direct_", score_columns),
                         paste0("population_", score_columns), covariate_names)
    for (column in numeric_columns) analysis[[column]] <- as.numeric(analysis[[column]])
    keep <- complete.cases(analysis) & Reduce(`&`, lapply(analysis[, numeric_columns], is.finite))
    analysis <- analysis[keep, , drop = FALSE]
    rownames(analysis) <- seq_len(nrow(analysis))
    if (!identical(sort(unique(analysis$phenotype)), c(0, 1))) {
        stop("The common complete sample must contain Bernoulli outcomes 0 and 1")
    }
    score_sds <- numeric(2L)
    names(score_sds) <- c("direct", "population")
    for (weight in names(score_sds)) {
        score_sds[[weight]] <- sd(analysis[[paste0(weight, "_proband")]])
        if (!is.finite(score_sds[[weight]]) || score_sds[[weight]] <= 0) {
            stop("Nonpositive proband score SD: ", weight)
        }
        for (column in score_columns) {
            name <- paste0(weight, "_", column)
            analysis[[name]] <- analysis[[name]] / score_sds[[weight]]
        }
    }
    for (column in covariate_names) {
        scale <- sd(analysis[[column]])
        if (!is.finite(scale) || scale <= 0) stop("Nonpositive covariate SD: ", column)
        analysis[[column]] <- (analysis[[column]] - mean(analysis[[column]])) / scale
    }
    analysis$FID <- factor(analysis$FID)
    list(data = analysis, score_sds = score_sds)
}


fit_comparison_glmm <- function(formula, data, label, maxfun) {
    failures <- character()
    for (optimizer in c("bobyqa", "Nelder_Mead")) {
        message("Fitting ", label, " using ", optimizer)
        result <- tryCatch({
            fit <- lme4::glmer(formula, data = data, family = binomial(link = "logit"),
                nAGQ = 1L, control = lme4::glmerControl(optimizer = optimizer,
                    optCtrl = list(maxfun = maxfun), calc.derivs = TRUE, tolPwrss = 1e-9))
            code <- fit@optinfo$conv$opt
            messages <- fit@optinfo$conv$lme4$messages
            # A zero random-intercept SD is handled explicitly by the influence
            # helper; unrelated convergence failures still invalidate the fit.
            messages <- messages[!grepl("boundary.*singular", messages, ignore.case = TRUE)]
            if ((length(code) && any(code != 0)) || length(messages)) {
                stop("Optimizer/convergence checks: ", paste(c(code, messages), collapse = "; "))
            }
            logistic_family_influence(fit)
            fit
        }, error = function(error) error)
        if (!inherits(result, "error")) return(result)
        failures <- c(failures, paste0(optimizer, ": ", conditionMessage(result)))
    }
    stop(label, " failed all optimizer attempts: ", paste(failures, collapse = "; "))
}


comparison_options <- function(arguments) {
    options <- list(phenoname = "eversmoker", `pgi-code` = "eversmoker", maxfun = "200000")
    allowed <- c("pgs-direct", "pgs-population", "phenofile", "covar", "phenoname",
                 "pgi-code", "outpath", "maxfun", "helper")
    if (any(arguments %in% c("--help", "-h"))) {
        cat("Usage: compare_logistic_pgs_ratios.R --pgs-direct FILE --pgs-population FILE",
            "--phenofile FILE --covar FILE --outpath PREFIX [--phenoname eversmoker]",
            "[--pgi-code eversmoker] [--maxfun 200000] [--helper FILE]\n")
        quit(status = 0L)
    }
    if (length(arguments) %% 2L) stop("Options require a value")
    for (index in if (length(arguments)) seq.int(1L, length(arguments), by = 2L) else integer()) {
        name <- sub("^--", "", arguments[[index]])
        if (!startsWith(arguments[[index]], "--") || !name %in% allowed) {
            stop("Unknown option: ", arguments[[index]])
        }
        options[[name]] <- arguments[[index + 1L]]
    }
    required <- c("pgs-direct", "pgs-population", "phenofile", "covar", "outpath")
    if (any(!required %in% names(options))) stop("Missing required options: ", paste(setdiff(required, names(options)), collapse = ", "))
    options$maxfun <- as.integer(options$maxfun)
    if (!is.finite(options$maxfun) || options$maxfun < 1L) stop("--maxfun must be positive")
    options
}


comparison_main <- function() {
    suppressPackageStartupMessages(library(lme4))
    opt <- comparison_options(commandArgs(trailingOnly = TRUE))
    script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
    if (is.null(opt$helper)) opt$helper <- file.path(dirname(normalizePath(script_file)), "logistic_direct_population_ratio.R")
    source(opt$helper)
    prepared <- prepare_comparison_data(opt[["pgs-direct"]], opt[["pgs-population"]],
                                        opt$phenofile, opt$covar, opt$phenoname)
    formula_1 <- phenotype ~ proband + age + sex + agesex + V1 + V2 + (1 | FID)
    formula_2 <- phenotype ~ proband + paternal + maternal + age + sex + agesex + V1 + V2 + (1 | FID)
    fits <- list()
    for (weight in c("direct", "population")) {
        data <- prepared$data
        for (score in c("proband", "paternal", "maternal")) data[[score]] <- data[[paste0(weight, "_", score)]]
        fits[[paste0(weight, "_1")]] <- fit_comparison_glmm(formula_1, data, paste(weight, "1-generation"), opt$maxfun)
        fits[[paste0(weight, "_2")]] <- fit_comparison_glmm(formula_2, data, paste(weight, "2-generation"), opt$maxfun)
    }
    result <- compare_logistic_ratio_models(fits$direct_1, fits$direct_2,
                                            fits$population_1, fits$population_2)
    result$comparison <- cbind(pgi_code = opt[["pgi-code"]], validation_code = opt$phenoname,
        ratio_model = "Logistic mixed model", result$comparison)
    result$diagnostics$proband_sd_before_scaling <- rep(unname(prepared$score_sds), each = 2L)
    result$diagnostics$tolPwrss <- 1e-9
    dir.create(dirname(opt$outpath), recursive = TRUE, showWarnings = FALSE)
    write.table(result$comparison, paste0(opt$outpath, ".comparison.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)
    write.table(result$coefficient_vcov, paste0(opt$outpath, ".coefficient_vcov.tsv"),
                sep = "\t", quote = FALSE)
    write.table(result$ratio_vcov, paste0(opt$outpath, ".ratio_vcov.tsv"),
                sep = "\t", quote = FALSE)
    write.table(result$diagnostics, paste0(opt$outpath, ".diagnostics.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)
    write.table(data.frame(model = names(result$estimates), estimate = result$estimates),
                paste0(opt$outpath, ".coefficients.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
    capture.output(sessionInfo(), file = paste0(opt$outpath, ".sessionInfo.txt"))
    print(result$comparison)
}

if (sys.nframe() == 0L) comparison_main()
