#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(lme4))

usage <- function() {
    cat(
        "Usage: run_logistic_lmm.R --pgs FILE --phenofile FILE --covar FILE ",
        "--phenoname NAME --outpath PREFIX [--dataset mcs] [--nAGQ 1] ",
        "[--maxfun 200000] [--ratio true]\n",
        sep = ""
    )
}

parse_options <- function(arguments) {
    options <- list(
        covar = NULL,
        phenoname = "eversmoker",
        dataset = "mcs",
        nAGQ = 1L,
        maxfun = 200000L,
        ratio = FALSE
    )
    allowed <- c(
        "pgs", "phenofile", "phenoname", "covar", "dataset", "outpath",
        "nAGQ", "maxfun", "ratio"
    )

    index <- 1L
    while (index <= length(arguments)) {
        argument <- arguments[[index]]
        if (argument %in% c("--help", "-h")) {
            usage()
            quit(status = 0L)
        }
        if (!startsWith(argument, "--")) {
            stop("Unexpected argument: ", argument)
        }
        key <- substring(argument, 3L)
        if (!(key %in% allowed)) {
            stop("Unknown option: ", argument)
        }
        if (index == length(arguments)) {
            stop("Missing value for option: ", argument)
        }
        options[[key]] <- arguments[[index + 1L]]
        index <- index + 2L
    }

    options$nAGQ <- as.integer(options$nAGQ)
    options$maxfun <- as.integer(options$maxfun)
    if (!(tolower(as.character(options$ratio)) %in% c("true", "false"))) {
        stop("--ratio must be true or false")
    }
    options$ratio <- tolower(as.character(options$ratio)) == "true"
    if (is.na(options$nAGQ) || options$nAGQ < 0L) {
        stop("--nAGQ must be a non-negative integer")
    }
    if (is.na(options$maxfun) || options$maxfun <= 0L) {
        stop("--maxfun must be a positive integer")
    }
    if (options$ratio && options$nAGQ != 1L) {
        stop("--ratio true requires --nAGQ 1 for the Laplace score covariance")
    }
    options
}

opt <- parse_options(commandArgs(trailingOnly = TRUE))
required_options <- c("pgs", "phenofile", "phenoname", "outpath")
missing_options <- required_options[vapply(
    required_options,
    function(name) is.null(opt[[name]]) || !nzchar(opt[[name]]),
    logical(1)
)]
if (length(missing_options) > 0L) {
    usage()
    stop("Missing required options: ", paste(missing_options, collapse = ", "))
}

read_input <- function(path) {
    read.table(
        path,
        header = TRUE,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        comment.char = "",
        quote = "",
        na.strings = c("NA", "NaN", "")
    )
}

required_columns <- function(data, columns, source) {
    missing <- setdiff(columns, names(data))
    if (length(missing) > 0L) {
        stop(source, " is missing columns: ", paste(missing, collapse = ", "))
    }
}

standardize <- function(x, name) {
    value_sd <- sd(x)
    if (!is.finite(value_sd) || value_sd <= 0) {
        stop("Cannot standardize ", name, ": non-positive or non-finite SD")
    }
    as.numeric((x - mean(x)) / value_sd)
}

pgs_input <- read_input(opt$pgs)
required_columns(
    pgs_input,
    c("FID", "IID", "proband", "paternal", "maternal"),
    opt$pgs
)
pgs <- pgs_input[, c("FID", "IID", "proband", "paternal", "maternal")]
pgs$FID <- as.character(pgs$FID)
pgs$IID <- as.character(pgs$IID)

phenotypes <- read_input(opt$phenofile)
required_columns(phenotypes, c("IID", opt$phenoname), opt$phenofile)
phenotypes <- phenotypes[, c("IID", opt$phenoname)]
names(phenotypes)[2L] <- "phenotype"
phenotypes$IID <- as.character(phenotypes$IID)
analysis <- merge(pgs, phenotypes, by = "IID", all = FALSE, sort = FALSE)

covariate_names <- c("age", "sex", "agesex", "V1", "V2")
if (!is.null(opt$covar) && nzchar(opt$covar)) {
    covariates <- read_input(opt$covar)
    required_columns(covariates, c("IID", covariate_names), opt$covar)
    covariates <- covariates[, c("IID", covariate_names)]
    covariates$IID <- as.character(covariates$IID)
} else {
    required_columns(pgs_input, c("IID", covariate_names), opt$pgs)
    covariates <- pgs_input[, c("IID", covariate_names)]
    covariates$IID <- as.character(covariates$IID)
}
analysis <- merge(analysis, covariates, by = "IID", all = FALSE, sort = FALSE)

numeric_columns <- c(
    "phenotype", "proband", "paternal", "maternal", covariate_names
)
for (column in numeric_columns) {
    analysis[[column]] <- as.numeric(analysis[[column]])
}
analysis <- analysis[complete.cases(analysis), ]
finite_rows <- Reduce(
    `&`,
    lapply(analysis[, numeric_columns, drop = FALSE], is.finite)
)
analysis <- analysis[finite_rows, ]

outcome_values <- sort(unique(analysis$phenotype))
if (length(outcome_values) != 2L || any(outcome_values != c(0, 1))) {
    stop(
        "The phenotype must contain both 0 and 1 after complete-case filtering; found: ",
        paste(outcome_values, collapse = ", ")
    )
}

score_names <- c("proband", "paternal", "maternal")
score_sd <- sd(analysis$proband)
if (!is.finite(score_sd) || score_sd <= 0) {
    stop("Proband PGI has a non-positive or non-finite SD")
}
for (score_name in score_names) {
    analysis[[score_name]] <- analysis[[score_name]] / score_sd
}
for (covariate_name in covariate_names) {
    analysis[[covariate_name]] <- standardize(
        analysis[[covariate_name]],
        covariate_name
    )
}
analysis$FID <- factor(analysis$FID)

family_sizes <- as.integer(table(analysis$FID))
case_count <- sum(analysis$phenotype == 1)
control_count <- sum(analysis$phenotype == 0)

control <- glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = opt$maxfun),
    calc.derivs = TRUE,
    # Score covariance needs the converged Laplace determinant and derivatives.
    # The standard PIRLS tolerance can leave a small lag in its stored weights.
    tolPwrss = if (opt$ratio) 1e-9 else 1e-7
)

fit_glmm <- function(formula, model_name) {
    message("Fitting ", model_name, " logistic mixed model")
    fit <- glmer(
        formula,
        data = analysis,
        family = binomial(link = "logit"),
        nAGQ = opt$nAGQ,
        control = control
    )

    optimizer_code <- fit@optinfo$conv$opt
    convergence_messages <- fit@optinfo$conv$lme4$messages
    if (length(optimizer_code) > 0L && any(optimizer_code != 0)) {
        stop(model_name, " optimizer returned code ", paste(optimizer_code, collapse = ","))
    }
    if (!is.null(convergence_messages)) {
        stop(
            model_name,
            " failed the lme4 convergence checks: ",
            paste(convergence_messages, collapse = "; ")
        )
    }
    fit
}

formula_1 <- phenotype ~ proband + age + sex + agesex + V1 + V2 + (1 | FID)
formula_2 <- phenotype ~ proband + paternal + maternal + age + sex + agesex +
    V1 + V2 + (1 | FID)

fit_1 <- fit_glmm(formula_1, "1-generation")
fit_2 <- fit_glmm(formula_2, "2-generation")

write_model <- function(fit, generation) {
    covariance <- as.matrix(vcov(fit))
    effects <- data.frame(
        term = names(fixef(fit)),
        estimate = as.numeric(fixef(fit)),
        se = sqrt(diag(covariance)),
        stringsAsFactors = FALSE
    )
    write.table(
        effects,
        paste0(opt$outpath, ".", generation, ".effects.txt"),
        row.names = FALSE,
        col.names = FALSE,
        quote = FALSE
    )
    write.table(
        covariance,
        paste0(opt$outpath, ".", generation, ".vcov.txt"),
        quote = FALSE
    )

    odds_ratios <- effects
    odds_ratios$odds_ratio <- exp(odds_ratios$estimate)
    odds_ratios$ci_lower <- exp(odds_ratios$estimate - 1.96 * odds_ratios$se)
    odds_ratios$ci_upper <- exp(odds_ratios$estimate + 1.96 * odds_ratios$se)
    write.table(
        odds_ratios,
        paste0(opt$outpath, ".", generation, ".odds_ratios.tsv"),
        sep = "\t",
        row.names = FALSE,
        quote = FALSE
    )
}

model_diagnostics <- function(fit, generation) {
    random_variance <- as.numeric(VarCorr(fit)[["FID"]][1, 1])
    gradient <- fit@optinfo$derivs$gradient
    max_gradient <- if (is.null(gradient)) NA_real_ else max(abs(gradient))
    data.frame(
        generation = generation,
        model = "logistic mixed model",
        link = "logit",
        coefficient_scale = "log odds per 1-SD proband PGI scale",
        n = nrow(analysis),
        cases = case_count,
        controls = control_count,
        prevalence = mean(analysis$phenotype),
        families = length(family_sizes),
        multi_member_families = sum(family_sizes > 1L),
        maximum_family_size = max(family_sizes),
        proband_pgi_sd_before_rescaling = score_sd,
        nAGQ = opt$nAGQ,
        optimizer = "bobyqa",
        tolPwrss = if (opt$ratio) 1e-9 else 1e-7,
        convergence = "OK",
        singular = isSingular(fit, tol = 1e-4),
        random_intercept_variance = random_variance,
        log_likelihood = as.numeric(logLik(fit)),
        AIC = AIC(fit),
        BIC = BIC(fit),
        max_absolute_gradient = max_gradient,
        stringsAsFactors = FALSE
    )
}

write_model(fit_1, 1L)
write_model(fit_2, 2L)
diagnostics <- rbind(
    model_diagnostics(fit_1, "1-generation"),
    model_diagnostics(fit_2, "2-generation")
)
write.table(
    diagnostics,
    paste0(opt$outpath, ".model_info.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

if (opt$ratio) {
    script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
    source(file.path(dirname(normalizePath(script_file)), "logistic_direct_population_ratio.R"))
    ratio_result <- logistic_direct_population_ratio(fit_1, fit_2)
    write.table(
        ratio_result$ratio,
        paste0(opt$outpath, ".direct_population_ratio.txt"),
        sep = "\t", row.names = FALSE, quote = FALSE
    )
    write.table(
        ratio_result$joint_vcov,
        paste0(opt$outpath, ".direct_population_ratio.vcov.txt"),
        sep = "\t", quote = FALSE
    )
    write.table(
        ratio_result$diagnostics,
        paste0(opt$outpath, ".direct_population_ratio.diagnostics.tsv"),
        sep = "\t", row.names = FALSE, quote = FALSE
    )
    cat("\nDirect/population effect ratio and family-cluster sandwich SE:\n")
    print(ratio_result$ratio)
}

cat("Phenotype:", opt$phenoname, "\n")
cat("Outcome model: logistic mixed model with family random intercept\n")
cat("Coefficient scale: log odds per 1-SD proband PGI scale\n")
cat("Covariates: age, sex, age-by-sex, V1, V2\n")
cat("Sample size of individuals with complete phenotype and PGS observations:",
    nrow(analysis), "\n")
cat("Cases:", case_count, "\n")
cat("Controls:", control_count, "\n")
cat("Families:", length(family_sizes), "\n")
cat("Families with more than one participant:", sum(family_sizes > 1L), "\n")
cat("Maximum family size:", max(family_sizes), "\n")
cat("Proband PGI SD before within-analysis rescaling:", score_sd, "\n")
cat("nAGQ:", opt$nAGQ, "\n")
cat("\n1-generation fixed effects:\n")
print(coef(summary(fit_1)))
cat("\n2-generation fixed effects:\n")
print(coef(summary(fit_2)))
cat("\nModel diagnostics:\n")
print(diagnostics)
