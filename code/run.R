# Run a simulation setting or replay selected saved replicates.
options(stringsAsFactors = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
root <- file.path(dirname(script), "..")
for (file in c("data.R", "methods.R", "loo.R", "cox.R", "experiment.R")) {
    source(file.path(root, "code", file))
}
arg <- function(name, default) {
    prefix <- paste0("--", name, "=")
    value <- commandArgs(TRUE)
    matched <- value[startsWith(value, prefix)]
    if (length(matched)) substring(matched[1L], nchar(prefix) + 1L) else default
}

mode <- match.arg(arg("mode", "replay"), c("replay", "run"))
job <- as.integer(arg("job", "0"))
groups <- read.csv(file.path(root, "code", "settings.csv"))
if (job != 0L) groups <- groups[groups$job == job, ]
stopifnot(nrow(groups) > 0L)
results <- file.path(root, "results")
output <- arg("output", results)
seeds <- read.csv(file.path(root, "code", "subgroup_seeds.csv"))

for (i in seq_len(nrow(groups))) {
    g <- as.list(groups[i, ])
    if (g$experiment == "subgroup") g$seeds <- seeds[[paste0("seed_", g$master_seed)]]
    name <- paste0(g$id, ".rds")
    if (mode == "replay") {
        saved <- readRDS(file.path(results, "raw", name))
        trials <- unique(c(1L, min(37L, length(saved$trials)), length(saved$trials)))
        if (g$experiment == "subgroup") stopifnot(identical(saved$seeds, g$seeds[saved$trials]))
        if (g$design == "BRE" && g$ratio == "2to1") {
            trials <- unique(c(trials, which.max(abs(saved$raw[, "25", "u_loo"])),
                               which.max(saved$raw[, "25", "v_loo"])))
        }
        if (g$analysis == "cox" && is.finite(g$interval_length_limit)) {
            z <- qnorm(.975)
            theta <- saved$raw[, "25", "loo", "theta"]
            se <- saved$raw[, "25", "loo", "se"]
            width <- exp(theta + z * se) - exp(theta - z * se)
            trials <- unique(c(trials, which(!is.finite(width) | width > g$interval_length_limit)))
        }
        error <- 0
        for (b in trials) {
            actual <- compute_trial(saved$trials[b] + g$offset, g)
            reference <- if (g$analysis == "cox") {
                array(saved$raw[b, , , , drop = FALSE], dim(actual), dimnames(actual))
            } else {
                matrix(saved$raw[b, , , drop = FALSE], nrow(actual), dimnames = dimnames(actual))
            }
            comparison <- is.finite(reference)
            stopifnot(identical(is.finite(actual), comparison))
            delta <- abs(actual - reference) / (1 + abs(reference))
            tolerance <- array(1e-8, dim(actual), dimnames(actual))
            if (g$design == "BRE" && g$ratio == "2to1") {
                tolerance[, c("u_loo", "v_loo", "z_loo")] <- 2e-7
            }
            if (any(delta[comparison] >= tolerance[comparison])) {
                stop(g$id, " replicate ", b, " replay error: ", max(delta[comparison]))
            }
            error <- max(error, delta[comparison])
        }
        cat(g$id, length(trials), "replicates, maximum scaled error", error, "\n")
    } else {
        B <- as.integer(arg("B", as.character(g$replicates)))
        stopifnot(B > 0L, B <= g$replicates)
        directory <- file.path(output, "raw")
        dir.create(directory, recursive = TRUE, showWarnings = FALSE)
        path <- file.path(directory, name)
        if (file.exists(path)) {
            previous <- readRDS(path)
            if (!identical(previous$trials, seq_len(B)) ||
                (g$experiment == "subgroup" && !identical(previous$seeds, g$seeds[seq_len(B)]))) {
                stop("Existing output uses a different replicate count or seed stream. Choose another --output directory.")
            }
            cat(g$id, "already saved\n")
            next
        }
        raw <- NULL
        for (b in seq_len(B)) {
            fit <- compute_trial(b + g$offset, g)
            if (is.null(raw)) {
                raw <- array(NA_real_, c(B, dim(fit)), c(list(NULL), dimnames(fit)))
            }
            if (g$analysis == "cox") raw[b, , , ] <- fit else raw[b, , ] <- fit
            if (b %% 1000L == 0L) {
                cat(g$id, b, "/", B, "\n")
                flush.console()
            }
        }
        pending <- tempfile(tmpdir = directory)
        saved <- list(trials = seq_len(B), raw = raw)
        if (g$experiment == "subgroup") saved$seeds <- g$seeds[saved$trials]
        saveRDS(saved, pending, compress = "xz")
        stopifnot(file.rename(pending, path))
    }
}
