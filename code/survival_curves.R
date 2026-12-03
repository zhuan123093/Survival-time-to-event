# Compute empirical counterfactual survival in simulation setting 1.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
code <- dirname(script)
output <- file.path(code, "..", "results", "plot_data")
args <- commandArgs(TRUE)
if (length(args)) output <- args[[1L]]
dir.create(output, recursive = TRUE, showWarnings = FALSE)

generator <- new.env()
sys.source(file.path(code, "data.R"), envir = generator)
sys.source(file.path(code, "experiment.R"), envir = generator)
administrative_censoring <- generator$administrative_censoring
generator$administrative_censoring <- function(entry, event_time, cfg) {
    observed <- administrative_censoring(entry, event_time, cfg)
    c(observed, list(event_time = event_time))
}

setting <- as.list(subset(read.csv(file.path(code, "settings.csv")),
                          id == "subgroup_1to1_H0"))
seeds <- read.csv(file.path(code, "subgroup_seeds.csv"))
setting$seeds <- seeds[[paste0("seed_", setting$master_seed)]]
stopifnot(setting$allocation == 0.5, setting$subgroup_effect == 0.5, setting$logHR == 0)

setting$n <- 50000L
draw <- generator$generate_data(1L, setting)
stopifnot(sum(draw$A == 0L) == 25000L, sum(draw$A == 1L) == 25000L,
          sum(draw$status) == 35000L)
subgroup <- (draw$X[, "subgroup"] + 1) / 2
base_time <- draw$event_time / exp(-setting$subgroup_effect * abs(subgroup - draw$A))
control_time <- base_time * exp(-setting$subgroup_effect * subgroup)
treatment_time <- base_time * exp(-setting$subgroup_effect * (1 - subgroup))
stopifnot(isTRUE(all.equal(ifelse(draw$A == 1L, treatment_time, control_time),
                          draw$event_time, tolerance = 1e-12)))

landmarks <- c(0, 6, 12, 24, 36, 48, 60)
time <- sort(unique(c(landmarks, control_time, treatment_time)))
control_count <- setting$n - findInterval(time, sort(control_time))
treatment_count <- setting$n - findInterval(time, sort(treatment_time))
stopifnot(all(diff(control_count) <= 0), all(diff(treatment_count) <= 0),
          control_count[1L] == setting$n, treatment_count[1L] == setting$n,
          tail(control_count, 1L) == 0, tail(treatment_count, 1L) == 0)
for (point in landmarks) {
    index <- match(point, time)
    stopifnot(control_count[index] == sum(control_time > point),
              treatment_count[index] == sum(treatment_time > point))
}
curves <- data.frame(time = time, all_control_survival = control_count / setting$n,
                     all_treatment_survival = treatment_count / setting$n)
write.csv(curves, file.path(output, "counterfactual_survival_n50000.csv"), row.names = FALSE)
gap <- (treatment_count - control_count) / setting$n
largest <- which.max(abs(gap))
cat(sprintf("Seed %d, sample %d, max gap %.3f percentage points at t = %.3f\n",
            draw$seed, setting$n, 100 * abs(gap[largest]), time[largest]))
