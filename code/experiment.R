dimensions <- function(g) as.integer(strsplit(as.character(g$ps), ",", fixed = TRUE)[[1L]])
setting_methods <- function(g) strsplit(g$methods, ",", fixed = TRUE)[[1L]]

generate_data <- function(trial, g) {
    n <- g$n
    allocation_offset <- if (g$allocation == .5) 0L else 40000000L
    n1 <- ceiling(n * g$allocation)
    stratum <- factor(rep(1L, n))
    if (g$experiment == "subgroup") {
        seed <- g$seeds[[trial]]
        set.seed(seed)
        subgroup <- rbinom(n, 1L, .5)
        if (g$design == "CAR") {
            stratum <- factor(rep(1:3, each = n %/% 3L))
            X <- matrix(rnorm(n * 25L), n, 25L)
            X[, 1L] <- qnorm((as.integer(stratum) - 1L + runif(n)) / 3)
            error <- rnorm(n)
            size <- n %/% 3L
            treated <- ceiling(size * g$allocation)
            assignment <- rep(0:1, c(size - treated, treated))
            A <- unlist(lapply(levels(stratum), function(s) sample(assignment)), use.names = FALSE)
            entry <- runif(n, 0, 6)
        } else {
            X <- matrix(rnorm(n * 4L), n, 4L)
            error <- rnorm(n)
            A <- sample(rep(0:1, c(n - n1, n1)))
            entry <- runif(n, 0, 6)
            X <- cbind(X, matrix(rnorm(n * 21L), n, 21L))
        }
        Z <- (.4 * rowSums(X[, 1:15, drop = FALSE]) + error) / sqrt(3.4)
        base_time <- -pnorm(Z, log.p = TRUE) / (log(2) / 12)
        event_time <- base_time * exp(-g$subgroup_effect * abs(subgroup - A) - g$logHR * A)
        X <- cbind(subgroup = 2 * subgroup - 1, X)
    } else if (g$design == "CAR") {
        seed <- 3090517L + allocation_offset / 2L + trial
        set.seed(seed)
        # Keep the random-number sequence used for the stratified experiment.
        draws <- matrix(rnorm(n * 30L), n)
        stratum <- factor(rep(1:3, each = 50L), levels = 1:3)
        tertile <- qnorm((as.integer(stratum) - 1 + runif(n)) / 3)
        treated <- ceiling(50 * g$allocation)
        A <- unlist(lapply(1:3, function(s) {
            sample(c(rep.int(1L, treated), rep.int(0L, 50L - treated)))
        }))
        entry <- runif(n, 0, 6)
        base_exp <- rexp(n)
        X <- cbind(tertile, draws[, c(1L, 3:25), drop = FALSE])
        signal <- .4 * rowSums(X[, 1:15, drop = FALSE])
        event_time <- base_exp / ((log(2) / 12) * exp(signal + g$logHR * A))
    } else {
        design_offset <- if (g$design == "BRE") 80000000L else 0L
        gamma_offset <- if (g$experiment == "gamma") 900000000L else 0L
        seed <- 41027000L + design_offset + allocation_offset + n * 20000L + trial + gamma_offset
        set.seed(seed)
        X <- if (g$experiment == "gamma") {
            matrix((rgamma(n * 25L, shape = 2, scale = 1) - 2) / sqrt(2), n)
        } else {
            matrix(rnorm(n * 25L), n)
        }
        A <- if (g$design == "CRE") {
            sample(c(rep.int(1L, n1), rep.int(0L, n - n1)))
        } else {
            rbinom(n, 1L, g$allocation)
        }
        entry <- runif(n, 0, 6)
        if (g$experiment == "marginal_ph") {
            error <- rnorm(n)
            Z <- (.4 * rowSums(X[, 1:15, drop = FALSE]) + error) / sqrt(3.4)
            base_exp <- -pnorm(Z, log.p = TRUE)
            signal <- 0
        } else {
            base_exp <- rexp(n)
            signal <- .4 * rowSums(X[, 1:15, drop = FALSE])
        }
        event_time <- base_exp / ((log(2) / 12) * exp(signal + g$logHR * A))
    }
    observed <- administrative_censoring(entry, event_time, list(event_fraction = .7))
    c(list(X = X, A = A, stratum = stratum, seed = seed), observed)
}

fit_logrank_methods <- function(d, ps, methods, stratified, subgroup = FALSE,
                                ols_from_package = !subgroup) {
    n <- length(d$A)
    if (stratified) {
        der <- compute_stratified_derived_outcomes(d$time, d$status, d$A, d$stratum)
        lr <- c(u = der$score / n, v = der$information / n)
        X <- d$X
        for (s in levels(d$stratum)) {
            index <- d$stratum == s
            X[index, ] <- scale(X[index, , drop = FALSE], TRUE, FALSE)
        }
        intercept <- model.matrix(~ 0 + d$stratum)
        oracle_scale <- rep(1, ncol(X))
        oracle_scale[1L + as.integer(subgroup)] <- sqrt(mean(oracle_CAR_moments()$variance))
        oracle_X <- sweep(X, 2L, oracle_scale, "/")
    } else {
        der <- compute_derived_outcomes(d$time, d$status, d$A)
        lr <- fit_logrank(d$time, d$status, d$A)[c("u", "v")]
        X <- scale(d$X, TRUE, FALSE)
        intercept <- matrix(1, n, 1L)
        oracle_X <- X
    }
    if ("loo" %in% methods) {
        loo <- loo_fit(cbind(intercept, X), d$A, der$O0, der$O1, ps + ncol(intercept))
    }
    pooled_methods <- intersect(c("cloo", "ploo"), methods)
    test_ols <- "ols" %in% methods
    test_dof <- "dof" %in% methods
    stratum <- if (stratified) d$stratum else NULL
    rows <- lapply(seq_along(ps), function(j) {
        cols <- seq_len(ps[j])
        fits <- list(lr = lr)
        if (test_ols && ols_from_package) {
            fits$ols <- fit_robincar_logrank(d$X[, cols, drop = FALSE], d$A, d$time, d$status, stratum)
        }
        if (test_dof || (test_ols && !ols_from_package)) {
            robin <- shared_robin(d$X[, cols, drop = FALSE], d$A, der$O0, der$O1, der, stratum)
            if (test_dof) fits$dof <- robin[c("u_dof", "v_dof")]
            if (test_ols && !ols_from_package) fits$ols <- robin[c("u_ols", "v_ols")]
        }
        if ("loo" %in% methods) fits$loo <- loo[j, ]
        if (length(pooled_methods)) {
            pooled <- pooled_fit(X[, cols, drop = FALSE], d$A, der$O0, der$O1,
                                 der$information / n, methods = pooled_methods)
            for (method in pooled_methods) fits[[method]] <- pooled[method, c("u", "v")]
        }
        if ("oracle" %in% methods) {
            oracle <- pooled_fit(oracle_X[, cols, drop = FALSE], d$A, der$O0, der$O1,
                                 der$information / n, methods = "oracle")
            fits$oracle <- oracle["oracle", c("u", "v")]
        }
        unlist(lapply(methods, function(method) {
            uv <- unname(fits[[method]])
            z <- if (all(is.finite(uv)) && uv[2L] > 0) sqrt(n) * uv[1L] / sqrt(uv[2L]) else NA_real_
            setNames(c(uv, z), paste0(c("u_", "v_", "z_"), method))
        }))
    })
    raw <- do.call(rbind, rows)
    rownames(raw) <- as.character(ps)
    raw
}

compute_trial <- function(trial, g) {
    d <- generate_data(trial, g)
    ps <- dimensions(g) + as.integer(g$experiment == "subgroup")
    stopifnot(sum(d$status) == ceiling(.7 * g$n), d$entry_gap > 0)
    raw <- if (g$analysis == "cox") {
        fit_cox(d, ps)
    } else {
        fit_logrank_methods(d, ps, setting_methods(g), g$design == "CAR", g$experiment == "subgroup")
    }
    dimnames(raw)[[1L]] <- as.character(dimensions(g))
    raw
}
