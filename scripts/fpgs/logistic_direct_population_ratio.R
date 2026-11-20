# Cross-model covariance for two random-intercept logistic mixed models.
# Each cluster contributes its Laplace-approximated marginal log likelihood.
# Differentiating in BOTH the fixed effects and random-intercept SD includes
# uncertainty from estimating the variance component.  The observed joint
# Hessian supplies the bread; stacked family scores supply the sandwich meat.

laplace_family_loglik <- function(parameters, X, y, family_index) {
    theta <- parameters[[1L]]
    beta <- parameters[-1L]
    eta_fixed <- as.numeric(X %*% beta)
    family_index <- as.integer(family_index)
    n_families <- max(family_index)
    family_sum <- function(values) {
        as.numeric(rowsum(values, family_index, reorder = TRUE))
    }
    u <- numeric(n_families)
    converged <- FALSE
    for (iteration in seq_len(100L)) {
        probability <- plogis(eta_fixed + theta * u[family_index])
        curvature <- 1 + theta^2 * family_sum(probability * (1 - probability))
        step <- (theta * family_sum(y - probability) - u) / curvature
        # The conditional objective is strictly concave; capping Newton steps
        # keeps large starting displacements stable for separated families.
        step <- pmax(-2, pmin(2, step))
        u <- u + step
        if (max(abs(step)) < 1e-11) {
            converged <- TRUE
            break
        }
    }
    if (!converged) stop("Conditional random-effect modes failed to converge")
    eta <- eta_fixed + theta * u[family_index]
    probability <- plogis(eta)
    curvature <- 1 + theta^2 * family_sum(probability * (1 - probability))
    # log(1 + exp(eta)), evaluated without overflow.
    log_normalizer <- pmax(eta, 0) + log1p(exp(-abs(eta)))
    family_sum(y * eta - log_normalizer) - 0.5 * u^2 - 0.5 * log(curvature)
}


logistic_family_influence <- function(fit, term = "proband") {
    if (!inherits(fit, "glmerMod") || family(fit)$family != "binomial" ||
        family(fit)$link != "logit") {
        stop("Expected a binomial-logit glmer model")
    }
    if (lme4::getME(fit, "devcomp")$dims[["nAGQ"]] != 1L) {
        stop("Laplace score covariance requires glmer nAGQ=1")
    }
    theta <- lme4::getME(fit, "theta")
    Zt <- lme4::getME(fit, "Zt")
    if (length(theta) != 1L || any(Matrix::colSums(Zt != 0) != 1) ||
        any(Zt@x != 1)) {
        stop("Exactly one unweighted random intercept per observation is required")
    }
    if (!is.null(model.offset(model.frame(fit))) ||
        any(stats::weights(fit, type = "prior") != 1)) {
        stop("Offset and weighted logistic models are not supported")
    }
    X <- lme4::getME(fit, "X")
    y <- lme4::getME(fit, "y")
    if (any(!y %in% c(0, 1))) stop("Individual Bernoulli outcomes are required")
    group <- droplevels(lme4::getME(fit, "flist")[[1L]])
    family_index <- as.integer(group)
    n_families <- nlevels(group)
    if (n_families < 3L) stop("At least three independent families are required")
    if (!(term %in% colnames(X))) stop("Coefficient not found: ", term)
    parameters <- c(theta, lme4::fixef(fit))
    loglik <- laplace_family_loglik(parameters, X, y, family_index)
    fitted_loglik <- as.numeric(logLik(fit))
    discrepancy <- sum(loglik) - fitted_loglik
    if (abs(discrepancy) > max(1e-5, length(y) * 1e-7)) {
        stop("Family Laplace likelihood disagrees with lme4 by ", discrepancy)
    }
    boundary <- as.numeric(theta) <= 1e-4
    keep <- if (boundary) seq.int(2L, length(parameters)) else seq_along(parameters)
    scores <- matrix(NA_real_, nrow = n_families, ncol = length(keep))
    for (column in seq_along(keep)) {
        index <- keep[[column]]
        step <- .Machine$double.eps^(1 / 3) * (1 + abs(parameters[[index]]))
        upper <- lower <- parameters
        upper[[index]] <- upper[[index]] + step
        lower[[index]] <- lower[[index]] - step
        scores[, column] <- (
            laplace_family_loglik(upper, X, y, family_index) -
                laplace_family_loglik(lower, X, y, family_index)
        ) / (2 * step)
    }
    hessian <- fit@optinfo$derivs$Hessian
    if (is.null(hessian) || !all(dim(hessian) == length(parameters))) {
        stop("The joint lme4 Hessian for theta and fixed effects is unavailable")
    }
    # lme4 stores the Hessian of -2 log L, not -log L.
    information <- hessian[keep, keep, drop = FALSE] / 2
    inverse_information <- chol2inv(chol(information))
    coefficient_index <- match(match(term, colnames(X)) + 1L, keep)
    scaled_score <- colSums(scores) / sqrt(diag(information))
    if (max(abs(scaled_score)) > 0.05) {
        stop("Laplace score is not sufficiently close to zero at fitted parameters: ",
             max(abs(scaled_score)))
    }
    scores <- sweep(scores, 2L, colMeans(scores), FUN = "-")
    influence <- as.numeric(scores %*% inverse_information[, coefficient_index])
    names(influence) <- levels(group)
    list(
        influence = influence,
        estimate = as.numeric(lme4::fixef(fit)[[term]]),
        model_se = sqrt(as.matrix(vcov(fit))[term, term]),
        n = length(y),
        response = y,
        row_names = rownames(model.frame(fit)),
        groups = as.character(group),
        diagnostics = data.frame(
            n_families = n_families,
            random_intercept_sd = as.numeric(theta),
            boundary = boundary,
            laplace_loglik = sum(loglik),
            lme4_loglik = fitted_loglik,
            loglik_difference = discrepancy,
            max_scaled_score = max(abs(scaled_score)),
            hessian_condition = kappa(information),
            model_based_se = sqrt(as.matrix(vcov(fit))[term, term]),
            stringsAsFactors = FALSE
        )
    )
}


logistic_direct_population_ratio <- function(fit_1, fit_2, term = "proband") {
    population <- logistic_family_influence(fit_1, term)
    direct <- logistic_family_influence(fit_2, term)
    if (!identical(population$row_names, direct$row_names) ||
        !identical(population$response, direct$response) ||
        !identical(population$groups, direct$groups) ||
        !identical(as.numeric(lme4::getME(fit_1, "X")[, term]),
                   as.numeric(lme4::getME(fit_2, "X")[, term]))) {
        stop("Both logistic models must use the same observations and families")
    }
    family_ids <- names(direct$influence)
    if (!setequal(family_ids, names(population$influence))) {
        stop("The two models do not contain identical families")
    }
    influence <- cbind(
        direct = direct$influence,
        population = population$influence[family_ids]
    )
    n_families <- nrow(influence)
    joint_vcov <- crossprod(influence) * n_families / (n_families - 1)
    correlation <- joint_vcov[1L, 2L] / sqrt(prod(diag(joint_vcov)))
    status <- "ok"
    if (population$estimate == 0) {
        ratio <- se <- NA_real_
        status <- "zero_population_effect"
    } else {
        ratio <- direct$estimate / population$estimate
        gradient <- c(1 / population$estimate, -ratio / population$estimate)
        # Equivalent to gradient' V gradient, evaluated through the influences
        # to avoid cancellation when the two coefficients are almost identical.
        variance <- sum(as.numeric(influence %*% gradient)^2) * n_families / (n_families - 1)
        if (!is.finite(variance) || variance < 0) {
            stop("Invalid delta-method variance: ", variance)
        }
        se <- sqrt(variance)
        if (abs(population$estimate) < 1.96 * sqrt(joint_vcov[2L, 2L])) {
            status <- "weak_population_effect"
        }
    }
    diagnostics <- rbind(
        cbind(generation = "1-generation", population$diagnostics),
        cbind(generation = "2-generation", direct$diagnostics)
    )
    diagnostics$sandwich_se <- sqrt(diag(joint_vcov))[c(2L, 1L)]
    list(
        ratio = data.frame(
            ratio = ratio,
            se = se,
            direct = direct$estimate,
            population = population$estimate,
            direct_se = sqrt(joint_vcov[1L, 1L]),
            population_se = sqrt(joint_vcov[2L, 2L]),
            covariance = joint_vcov[1L, 2L],
            sampling_correlation = correlation,
            n = direct$n,
            status = status,
            method = paste0(
                "Delta method; stacked family-cluster sandwich of Laplace scores ",
                "including random-intercept SD; G/(G-1) correction"
            ),
            stringsAsFactors = FALSE
        ),
        joint_vcov = joint_vcov,
        diagnostics = diagnostics
    )
}
