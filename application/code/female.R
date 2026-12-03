# Stratified analysis of previously treated women in ACTG175.
raw <- read.table(file.path(root, "application/data/ACTG175.txt"), header = TRUE)
eligible <- subset(raw, gender == 0L & str2 == 1L)
d <- subset(eligible, arms %in% c(0L, 3L))
A <- as.integer(d$arms == 3L)
n <- nrow(d)
S <- factor(d$strat)
counts <- tabulate(A + 1L, nbins = 2L)
prob <- counts / n
pair_prob <- (tcrossprod(counts) - diag(counts)) / (n * (n - 1))
q <- prob[2L]
z975 <- qnorm(.975)
logrank_methods <- c("lr", "ols", "dof", "loo", "cloo", "ploo")
hr_methods <- c("lr", "ols", "ploo")
ps <- c(5L, 8L, 10L)
fields <- c("cd40", "symptom", "karnof", "cd80", "drugs", "z30",
            "age", "race", "preanti", "wtkg")
stopifnot(n == 115L, all(counts == c(56L, 59L)),
          sum(d$cens[A == 0L]) == 22L, sum(d$cens[A == 1L]) == 16L,
          !anyNA(d[, fields]))
X <- scale(as.matrix(d[, fields]))

center_within <- function(x, strata) {
    for (rows in split(seq_len(nrow(x)), strata)) {
        x[rows, ] <- scale(x[rows, , drop = FALSE], center = TRUE, scale = FALSE)
    }
    x
}

fit_application <- function() {
    X_centered <- center_within(X, S)
    intercept <- model.matrix(~ 0 + S)
    check_design <- cbind(intercept, X_centered)
    for (a in 0:1) {
        arm <- check_design[A == a, , drop = FALSE]
        ranks <- vapply(seq_len(nrow(arm)), function(i) {
            qr(arm[-i, , drop = FALSE])$rank
        }, integer(1))
        stopifnot(all(ranks == ncol(check_design)))
    }

    logrank <- compute_stratified_derived_outcomes(d$days, d$cens, A, S)
    conventional <- fit_logrank(d$days, d$cens, A, S)
    stopifnot(abs(logrank$bridge_error) < 1e-10,
              abs(logrank$score / n - conventional["u"]) < 1e-10)
    tests <- fit_logrank_methods(list(X = X, A = A, time = d$days, status = d$cens,
                                     stratum = S), ps, logrank_methods, stratified = TRUE,
                                 ols_from_package = FALSE)

    indices <- split(seq_len(n), S)
    layer_risks <- lapply(indices, function(i) prepare_risk(d$days[i], d$cens[i], A[i]))
    stack <- function(name) unlist(lapply(layer_risks, `[[`, name), use.names = FALSE)
    risk <- list(n = n, d = stack("d"), d1 = stack("d1"), odds = stack("odds"),
                 lower = sum(lengths(indices) * stack("lower")) / n,
                 upper = sum(lengths(indices) * stack("upper")) / n)
    pilot <- solve_roots(0, risk)
    stopifnot(pilot$ok)
    cox <- coxph(Surv(days, cens) ~ A + strata(S), data = d, ties = "breslow",
                 control = coxph.control(eps = 1e-11))
    stopifnot(abs(pilot$theta - coef(cox)[["A"]]) < 1e-8,
              abs(1 / sqrt(n * pilot$g) - sqrt(vcov(cox)[1, 1])) < 1e-8)

    O0 <- O1 <- numeric(n)
    for (j in seq_along(indices)) {
        i <- indices[[j]]
        scores <- derived_cox(pilot$theta, layer_risks[[j]], A[i])
        O0[i] <- scores$O0
        O1[i] <- scores$O1
    }
    observed <- ifelse(A == 1L, O1, O0)
    score <- mean((2 * A - 1) * observed)
    stopifnot(abs(score - evaluate(pilot$theta, risk)$u) < 1e-10)
    y <- observed / prob[A + 1L]
    pair_weight <- (tcrossprod(prob) / pair_prob)[A + 1L, A + 1L]
    diag(pair_weight) <- 0

    logrank_rows <- hr_rows <- vector("list", length(ps))
    for (j in seq_along(ps)) {
        p <- ps[j]
        columns <- seq_len(p)
        x <- X_centered[, columns, drop = FALSE]
        u <- tests[j, paste0("u_", logrank_methods)]
        variance <- tests[j, paste0("v_", logrank_methods)]
        variance[1L] <- conventional["v"]
        stopifnot(all(is.finite(u)), all(is.finite(variance)), all(variance > 0))
        sigma <- sqrt(variance)
        logrank_rows[[j]] <- data.frame(p, method = logrank_methods,
            numerator = sqrt(n) * unname(u), sigma = unname(sigma),
            statistic = sqrt(n) * unname(u / sigma),
            p_value = 2 * pnorm(-abs(sqrt(n) * unname(u / sigma))))

        ols <- shared_robin(X[, columns, drop = FALSE], A, O0, O1,
                            list(score = 0, information = 0), S)
        # Weight the Cox variance terms by the observed arm-pair counts.
        H <- x %*% mf_inverse(x)$W %*% t(x)
        h <- diag(H)
        adjustment <- mean((q - A) * (drop(H %*% y) - h * y))
        fitted <- solve_roots(c(0, ols["u_ols"], adjustment), risk, start = pilot$theta)
        first <- fitted$g[3L] - q * (1 - q) / n *
            sum((1 + outer(h, h, "+")) * tcrossprod(y) * H * pair_weight)
        kernel <- H * (outer(A - q, y) + outer(y, A - q))
        second <- sum((pair_weight * kernel^2)[upper.tri(H)]) / n
        v <- c(fitted$g[1L], fitted$g[2L] + ols["v_ols"], first + second)
        stopifnot(all(fitted$ok), max(abs(fitted$residual)) < 1e-10,
                  all(is.finite(v)), all(v > 0), all(fitted$g > 0))
        se <- sqrt(v / n) / fitted$g
        hr_rows[[j]] <- data.frame(p, method = hr_methods, HR = exp(fitted$theta),
            lower = exp(fitted$theta - z975 * se), upper = exp(fitted$theta + z975 * se),
            se_log_HR = unname(se))
    }
    list(logrank = do.call(rbind, logrank_rows), hr = do.call(rbind, hr_rows))
}

results <- fit_application()
stopifnot(nrow(results$logrank) == 18L, nrow(results$hr) == 9L,
          all(results$hr$lower < results$hr$HR), all(results$hr$HR < results$hr$upper))
write.csv(results$logrank, file.path(out, "female_logrank.csv"), row.names = FALSE)
write.csv(results$hr, file.path(out, "female_hr.csv"), row.names = FALSE)
