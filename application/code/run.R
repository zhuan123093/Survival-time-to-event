# Reproduce both ACTG175 analyses.
options(stringsAsFactors = FALSE, digits = 16)
invisible(try(suppressWarnings(Sys.setlocale('LC_ALL', 'Chinese (Simplified)_China.utf8')), silent = TRUE))
suppressPackageStartupMessages(library(survival))
script <- sub('^--file=', '', commandArgs()[grepl('^--file=', commandArgs())][1])
root <- file.path(dirname(script), '..', '..')
arg <- function(name, default) {
    value <- grep(paste0('^--', name, '='), commandArgs(TRUE), value = TRUE)
    if (length(value)) sub('^[^=]*=', '', value[1]) else default
}
out <- arg('output', file.path(root, 'application/results'))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (file in c('data.R', 'methods.R', 'loo.R', 'cox.R', 'experiment.R')) {
    source(file.path(root, 'code', file))
}

raw <- read.table(file.path(root, 'application/data/ACTG175.txt'), header = TRUE)
selected <- raw$arms %in% c(0, 3) & raw$strat == 3
d <- raw[selected, , drop = FALSE]
A <- as.integer(d$arms == 3)
n <- nrow(d)
q <- mean(A)
sets <- list(
    p5 = c('cd40', 'preanti', 'cd80', 'karnof', 'symptom'),
    p8 = c('cd40', 'preanti', 'cd80', 'age', 'wtkg', 'karnof', 'symptom', 'gender'),
    p14 = c('cd40', 'preanti', 'cd80', 'age', 'wtkg', 'karnof', 'symptom', 'gender',
            'hemo', 'homo', 'drugs', 'race', 'oprior', 'z30')
)
stopifnot(n == 434L, sum(A) == 221L, sum(d$cens) == 148L,
          sum(d$cens[A == 1]) == 56L, sum(d$cens[A == 0]) == 92L,
          !anyNA(d[, c(sets$p14, 'days', 'cens')]))

der <- compute_derived_outcomes(d$days, d$cens, A)
lr <- fit_logrank(d$days, d$cens, A)
risk <- prepare_risk(d$days, d$cens, A)
pilot <- solve_roots(0, risk)
cox_outcomes <- derived_cox(pilot$theta, risk, A)
observed <- ifelse(A == 1L, cox_outcomes$O1, cox_outcomes$O0)
cox_model <- coxph(Surv(days, cens) ~ A, data = d, ties = "breslow",
                   control = coxph.control(eps = 1e-11))
stopifnot(abs(pilot$theta - coef(cox_model)) < 1e-8, abs(cox_outcomes$bridge) < 1e-10)

hr_interval <- function(p, method, theta, se) {
    data.frame(p, method, HR = exp(theta), lower = exp(theta - qnorm(.975) * se),
               upper = exp(theta + qnorm(.975) * se))
}

checks <- list(data.frame(set = 'all', check = 'derived_score_bridge', error = abs(der$bridge_error)))
test_rows <- diagnostics <- hr_rows <- list()
for (sn in names(sets)) {
    X <- scale(as.matrix(d[sets[[sn]]]), TRUE, TRUE)
    p <- ncol(X)
    inv <- mf_inverse(X)
    H <- tcrossprod(X %*% inv$W, X)
    h <- diag(H)
    arm_rank <- vapply(0:1, function(a) qr(cbind(1, X[A == a, , drop = FALSE]))$rank, integer(1))
    stopifnot(inv$rank == p, all(arm_rank == p + 1L))
    pooled <- pooled_fit(X, A, der$O0, der$O1, der$information/n, methods = c('cloo', 'ploo'))
    robin <- shared_robin(X, A, der$O0, der$O1, der)
    loo <- loo_fit(cbind(1, X), A, der$O0, der$O1, p + 1L)[1L, ]
    fits <- rbind(
        lr = lr[c('u', 'v')],
        ols = c(u = unname(robin['u_ols']), v = unname(robin['v_ols'])),
        dof = c(u = unname(robin['u_dof']), v = unname(robin['v_dof'])),
        loo = loo,
        pooled[, c('u', 'v')]
    )
    for (method in rownames(fits)) {
        u <- fits[method, 'u']
        v <- fits[method, 'v']
        test_rows[[length(test_rows) + 1L]] <- data.frame(
            set = sn, p, n, events = sum(d$cens), method,
            u, sqrt_n_u = sqrt(n) * u, variance = v, sigma = sqrt(v),
            se_u = sqrt(v/n), statistic = sqrt(n) * u/sqrt(v),
            I = if (method %in% rownames(pooled)) pooled[method, 'I'] else NA_real_,
            II = if (method %in% rownames(pooled)) pooled[method, 'II'] else NA_real_
        )
    }
    diagnostics[[sn]] <- data.frame(set = sn, p, n, rank0 = arm_rank[1], rank1 = arm_rank[2],
                                   max_h = max(h), fields = paste(sets[[sn]], collapse = ';'))

    # Dense off-diagonal formulas independently check the pooled computations.
    y <- ifelse(A == 1, der$O1/q, der$O0/(1 - q))
    response <- der$O0 + der$O1
    off <- row(H) != col(H)
    u_literal <- mean(A * der$O1 - (1 - A) * der$O0 + (q - A) * (drop(H %*% y) - h * y))
    I_literal <- der$information/n - q * (1 - q)/n *
        sum(((1 + outer(h, h, '+') + H) * H * tcrossprod(response))[off])
    K1 <- H * outer(der$O1, der$O1, '+')
    K0 <- H * outer(der$O0, der$O0, '+')
    II_literal <- sum(((1 - q) * K1^2 + q * K0^2)[upper.tri(H)])/n
    checks[[length(checks) + 1L]] <- data.frame(set = sn, check = 'ploo_dense',
        error = max(abs(c(u_literal - pooled['ploo', 'u'],
                          I_literal - pooled['ploo', 'I'], II_literal - pooled['ploo', 'II']))))
    C <- sweep(H, 1, 1 - h, '/')
    diag(C) <- 0
    u_literal <- mean(A * der$O1 - (1 - A) * der$O0 + (q - A) * drop(C %*% y))
    I_literal <- der$information/n - q * (1 - q)/n *
        sum(((2 * C - crossprod(C) + C * t(C)) * tcrossprod(response))[off])
    K1 <- sweep(C, 2, der$O1, '*')
    K0 <- sweep(C, 2, der$O0, '*')
    II_literal <- sum(((1 - q) * (K1 + t(K1))^2 + q * (K0 + t(K0))^2)[upper.tri(H)])/n
    checks[[length(checks) + 1L]] <- data.frame(set = sn, check = 'cloo_dense',
        error = max(abs(c(u_literal - pooled['cloo', 'u'],
                          I_literal - pooled['cloo', 'I'], II_literal - pooled['cloo', 'II']))))

    # Marginal HRs use the Breslow score. The PLOO interval uses the CRE
    # working variance for the selected trial subgroup.
    hr_rows[[length(hr_rows) + 1L]] <- hr_interval(p, "lr", pilot$theta, sqrt(vcov(cox_model)[1L, 1L]))
    ols <- shared_robin(X, A, cox_outcomes$O0, cox_outcomes$O1, list(score = 0, information = 0))
    ols_root <- solve_roots(ols[["u_ols"]], risk, start = pilot$theta)
    ols_variance <- ols_root$g + ols[["v_ols"]]
    hr_rows[[length(hr_rows) + 1L]] <- hr_interval(
        p, "ols", ols_root$theta, sqrt(ols_variance / n) / ols_root$g)

    response <- observed / ifelse(A == 1L, q, 1 - q)
    adjustment <- mean((q - A) * (drop(H %*% response) - h * response))
    ploo_root <- solve_roots(adjustment, risk, start = pilot$theta)
    counts <- tabulate(A + 1L, nbins = 2L)
    same <- (n - 1) / n * counts / (counts - 1)
    pair_weight <- matrix((n - 1) / n, n, n)
    for (a in 0:1) pair_weight[A == a, A == a] <- same[a + 1L]
    diag(pair_weight) <- 0
    first <- ploo_root$g - q * (1 - q) / n *
        sum((1 + outer(h, h, "+")) * tcrossprod(response) * H * pair_weight)
    kernel <- H * (outer(A - q, response) + outer(response, A - q))
    second <- sum((pair_weight * kernel^2)[upper.tri(H)]) / n
    hr_rows[[length(hr_rows) + 1L]] <- hr_interval(
        p, "ploo", ploo_root$theta, sqrt((first + second) / n) / ploo_root$g)
}
tests <- do.call(rbind, test_rows)
checks <- do.call(rbind, checks)
stopifnot(nrow(tests) == 18L, all(tests$variance > 0), all(is.finite(tests$statistic)),
          max(checks$error) < 1e-10)
write.csv(tests, file.path(out, 'test_statistics.csv'), row.names = FALSE)
write.csv(do.call(rbind, diagnostics), file.path(out, 'design_diagnostics.csv'), row.names = FALSE)
write.csv(checks, file.path(out, 'formula_checks.csv'), row.names = FALSE)
write.csv(data.frame(arm = c('zidovudine', 'didanosine'), n = c(sum(A == 0), sum(A == 1)),
                    events = c(sum(d$cens[A == 0]), sum(d$cens[A == 1]))),
          file.path(out, 'sample_summary.csv'), row.names = FALSE)

display <- data.frame(p = tests$p, method = tests$method,
                      numerator = sprintf('%.4f', tests$sqrt_n_u),
                      sigma = sprintf('%.4f', tests$sigma), statistic = sprintf('%.3f', tests$statistic))
write.csv(display, file.path(out, 'table.csv'), row.names = FALSE)
hr <- do.call(rbind, hr_rows)
stopifnot(nrow(hr) == 9L, all(is.finite(as.matrix(hr[, c("HR", "lower", "upper")]))))
write.csv(hr, file.path(out, "hr_intervals.csv"), row.names = FALSE)
hr[, c("HR", "lower", "upper")] <- lapply(hr[, c("HR", "lower", "upper")], sprintf,
                                         fmt = "%.3f")
write.csv(hr, file.path(out, "hr_table.csv"), row.names = FALSE)

source(file.path(root, 'application/code/female.R'), local = new.env())
