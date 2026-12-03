# Calculate rejection rates and HR interval summaries from the saved replicates.
options(digits = 17)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
root <- file.path(dirname(script), "..")
source(file.path(root, "code", "experiment.R"))
groups <- read.csv(file.path(root, "code", "settings.csv"))
result_dir <- file.path(root, "results")
output <- grep("^--output=", commandArgs(TRUE), value = TRUE)
if (length(output)) result_dir <- sub("^--output=", "", output[1L])
collect <- "--collect" %in% commandArgs(TRUE)
critical <- qnorm(.975)
cutoff <- qnorm(.025)

logrank_summary <- function(raw, p, method, n) {
    u <- raw[, p, paste0("u_", method)]
    v <- raw[, p, paste0("v_", method)]
    z <- raw[, p, paste0("z_", method)]
    valid <- is.finite(u) & is.finite(v) & v > 0
    stopifnot(identical(valid, is.finite(z)),
              all(abs(z[valid] - sqrt(n) * u[valid] / sqrt(v[valid])) < 1e-12))
    rejects <- sum(z[valid] < cutoff)
    data.frame(valid = sum(valid), invalid = length(z) - sum(valid),
               rejects, rate = rejects / sum(valid))
}

interval_summary <- function(raw, p, method, truth, length_limit) {
    theta <- raw[, p, method, "theta"]
    se <- raw[, p, method, "se"]
    valid <- is.finite(theta) & is.finite(se) & se > 0
    lower <- theta[valid] - critical * se[valid]
    upper <- theta[valid] + critical * se[valid]
    width <- exp(upper) - exp(lower)
    kept <- is.finite(width) & width <= length_limit
    covered <- sum(lower[kept] <= truth & truth <= upper[kept])
    data.frame(valid = sum(kept), invalid = length(theta) - sum(kept),
               undefined = sum(!valid), excluded_wide = sum(!kept),
               covered, coverage = covered / sum(kept), expected_length = mean(width[kept]))
}

rejections <- intervals <- studentization <- list()
for (i in seq_len(nrow(groups))) {
    g <- groups[i, ]
    x <- readRDS(file.path(result_dir, "raw", paste0(g$id, ".rds")))
    raw <- x$raw
    stopifnot(identical(x$trials, seq_len(nrow(raw))),
              identical(as.integer(dimnames(raw)[[2L]]), dimensions(g)))
    for (p in dimnames(raw)[[2L]]) {
        for (method in setting_methods(g)) {
            key <- data.frame(group = g$id, n = g$n, design = g$design, scope = g$scope,
                              ratio = g$ratio, experiment = g$experiment, p = as.integer(p),
                              method, B = nrow(raw))
            if (g$analysis == "logrank") {
                rejections[[length(rejections) + 1L]] <- cbind(key, logrank_summary(raw, p, method, g$n))
            } else {
                intervals[[length(intervals) + 1L]] <- cbind(
                    key, interval_summary(raw, p, method, g$logHR, g$interval_length_limit))
            }
        }
        if (g$analysis == "logrank" && g$design == "CRE" &&
            g$experiment == "normal" && g$n == 100L) {
            u <- sqrt(g$n) * raw[, p, "u_ols"]
            v <- raw[, p, "v_ploo"]
            valid <- is.finite(u) & is.finite(v) & v > 0
            empirical_v <- var(u[is.finite(u)])
            studentization[[length(studentization) + 1L]] <- data.frame(
                group = g$id, ratio = g$ratio, scope = g$scope, p = as.integer(p),
                empirical_variance = empirical_v,
                ols = logrank_summary(raw, p, "ols", g$n)$rate,
                ols_with_ploo = mean(u[valid] / sqrt(v[valid]) < cutoff),
                ols_with_empirical = mean(u[is.finite(u)] / sqrt(empirical_v) < cutoff),
                ploo = logrank_summary(raw, p, "ploo", g$n)$rate)
        }
    }
}

results <- list(summary = rejections, cox_summary = intervals, studentization = studentization)
for (name in names(results)) {
    values <- do.call(rbind, results[[name]])
    path <- file.path(result_dir, paste0(name, ".csv"))
    if (collect) {
        write.csv(values, path, row.names = FALSE)
    } else {
        stopifnot(isTRUE(all.equal(values, read.csv(path), tolerance = 1e-13)))
    }
    cat(name, nrow(values), if (collect) "rows saved\n" else "rows verified\n")
}
