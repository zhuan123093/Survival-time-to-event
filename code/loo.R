# Arm-specific deleted predictions and the influence-function variance.
loo_fit <- function(X, A, O0, O1, dimensions) {
    observed <- ifelse(A == 1L, O1, O0)
    pi <- mean(A)
    tolerance <- max(dim(X)) * .Machine$double.eps
    arms <- lapply(0:1, function(a) {
        own <- which(A == a)
        model <- qr(X[own, , drop = FALSE], tol = tolerance)
        if (length(own) > ncol(X) && model$rank == ncol(X) &&
            identical(model$pivot, seq_len(ncol(X)))) {
            Q <- qr.Q(model)
            return(list(own = own, Q = Q, R = qr.R(model),
                        projected = drop(crossprod(Q, observed[own]))))
        }
        list(own = own)
    })
    result <- vapply(dimensions, function(p) {
        cols <- seq_len(p)
        design <- X[, cols, drop = FALSE]
        predictions <- lapply(arms, function(fit) {
            own <- fit$own
            if (!is.null(fit$Q)) {
                beta <- backsolve(fit$R[cols, cols, drop = FALSE], fit$projected[cols])
                prediction <- drop(design %*% beta)
                complement <- 1 - rowSums(fit$Q[, cols, drop = FALSE]^2)
                prediction[own] <- observed[own] - (observed[own] - prediction[own]) / complement
                return(prediction)
            }
            arm_design <- design[own, , drop = FALSE]
            model <- qr(arm_design, tol = tolerance)
            if (length(own) > p && model$rank == p) {
                prediction <- drop(design %*% qr.coef(model, observed[own]))
                complement <- 1 - rowSums(qr.Q(model)^2)
                prediction[own] <- observed[own] - qr.resid(model, observed[own]) / complement
                return(prediction)
            }
            # Use the Moore-Penrose inverse for saturated or rank-deficient arms.
            prediction <- drop(design %*% MASS::ginv(arm_design, tol = tolerance) %*% observed[own])
            for (i in own) {
                keep <- own[own != i]
                train <- design[keep, , drop = FALSE]
                prediction[i] <- drop(design[i, , drop = FALSE] %*%
                    MASS::ginv(train, tol = max(dim(train)) * .Machine$double.eps) %*% observed[keep])
            }
            prediction
        })
        phi <- (2 * A - 1) * observed + (pi - A) * (predictions[[1L]] + predictions[[2L]])
        u <- mean(phi)
        c(u = u, v = mean((phi - u)^2))
    }, c(u = 0, v = 0))
    t(result)
}
