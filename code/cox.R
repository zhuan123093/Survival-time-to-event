# Cox score, derived responses, and adjusted HR fits.
prepare_risk <- function(time,status,A) {
    n<-length(A); et<-sort(unique(time[status==1L]))
    ev<-which(status==1L); ix<-match(time[ev],et)
    d<-tabulate(ix,nbins=length(et)); d1<-tabulate(match(time[status==1L&A==1L],et),nbins=length(et))
    r1<-sum(A)-findInterval(et,sort(time[A==1L]),left.open=TRUE)
    r0<-sum(1-A)-findInterval(et,sort(time[A==0L]),left.open=TRUE)
    list(n=n,et=et,d=d,d1=d1,r1=r1,r0=r0,odds=log(r1)-log(r0),ev=ev,ix=ix,
         last=findInterval(time,et),lower=sum(d1[r1>0&r0>0])/n,
         upper=-sum((d-d1)[r1>0&r0>0])/n)
}

evaluate <- function(theta,risk) {
    w<-plogis(outer(risk$odds,theta,'+'))
    u<-(sum(risk$d1)-colSums(w*risk$d))/risk$n
    info<-colSums(w*(1-w)*risk$d)/risk$n
    list(u=u,g=info)
}

solve_roots <- function(adjustment,risk,start=0) {
    m<-length(adjustment); ans<-rep(NA_real_,m); residual<-rep(NA_real_,m)
    valid<-is.finite(adjustment)&risk$lower+adjustment>0&risk$upper+adjustment<0
    ii<-which(valid)
    if(!length(ii)) return(list(theta=ans,g=ans,residual=residual,ok=valid))
    cc<-adjustment[ii]; lo<-rep(start-1,length(ii)); hi<-rep(start+1,length(ii))
    for(k in 1:20) {
        bad<-evaluate(lo,risk)$u+cc<0
        if(!any(bad))break
        lo[bad]<-start-2*(start-lo[bad])
    }
    for(k in 1:20) {
        bad<-evaluate(hi,risk)$u+cc>0
        if(!any(bad))break
        hi[bad]<-start+2*(hi[bad]-start)
    }
    theta<-rep(start,length(ii)); active<-rep(TRUE,length(ii))
    for(k in 1:80) {
        jj<-which(active); if(!length(jj))break
        e<-evaluate(theta[jj],risk); f<-e$u+cc[jj]
        done<-abs(f)<2e-12
        active[jj[done]]<-FALSE
        jj<-jj[!done]; f<-f[!done]; gg<-e$g[!done]
        if(!length(jj))next
        lo[jj[f>0]]<-theta[jj[f>0]]; hi[jj[f<=0]]<-theta[jj[f<=0]]
        proposal<-theta[jj]+f/gg
        outside<-!is.finite(proposal)|proposal<=lo[jj]|proposal>=hi[jj]
        proposal[outside]<-(lo[jj[outside]]+hi[jj[outside]])/2
        theta[jj]<-proposal
    }
    e<-evaluate(theta,risk); good<-is.finite(theta)&abs(e$u+cc)<2e-10
    ans[ii[good]]<-theta[good];residual[ii]<-e$u+cc
    valid[ii]<-good
    list(theta=ans,g=evaluate(ans,risk)$g,residual=residual,ok=valid)
}

derived_cox <- function(theta,risk,A) {
    e<-exp(theta); denom<-risk$r0+e*risk$r1
    w0<-e*risk$r1/denom; w1<-risk$r0/denom
    inc<-risk$d/denom; c1<-c(0,cumsum(w1*inc));c0<-c(0,cumsum(w0*inc))
    O1<--e*c1[risk$last+1L];O0<--c0[risk$last+1L]
    O1[risk$ev]<-O1[risk$ev]+w1[risk$ix]
    O0[risk$ev]<-O0[risk$ev]+w0[risk$ix]
    bridge<-mean(A*O1-(1-A)*O0)-evaluate(theta,risk)$u
    list(O0=O0,O1=O1,bridge=bridge)
}

pair_cross_sum <- function(X, Z, response, linear_weight, column_squares = NULL) {
    diagonal <- rowSums(Z * X)
    off_prediction <- drop(Z %*% crossprod(X, response)) - diagonal * response
    value <- sum(linear_weight * response * off_prediction) +
        off_diagonal_product(Z, X, response)
    if (!is.null(column_squares)) {
        value <- value - sum(off_prediction^2 - column_squares * response^2)
    }
    value
}

cox_pooled <- function(X, A, observed, arm_prob, pair_prob) {
    pooled_methods <- c("cloo", "ploo", "oracle")
    n <- length(A)
    pi <- arm_prob[2L]
    response <- observed / arm_prob[A + 1L]
    inverse <- mf_inverse(X)
    ploo <- X %*% inverse$W
    h <- rowSums(ploo * X)
    safe <- inverse$rank == ncol(X) & (1 - h) > 1e-6
    cloo <- ploo
    cloo[safe, ] <- sweep(cloo[safe, , drop = FALSE], 1L, 1 - h[safe], "/")
    for (i in which(!safe)) {
        cloo[i, ] <- drop(X[i, , drop = FALSE] %*% mf_inverse(X[-i, , drop = FALSE])$W)
    }
    weights <- list(cloo = cloo, ploo = ploo, oracle = X / n)
    linear <- list(cloo = 2, ploo = 1 + 2 * h, oracle = 1)
    cloo_squares <- rowSums((X %*% crossprod(cloo)) * X) - rowSums(cloo * X)^2
    arms <- list(which(A == 0L), which(A == 1L))
    different <- prod(arm_prob) / pair_prob[1L, 2L]
    same_increment <- arm_prob^2 / diag(pair_prob) - different
    moments <- crossprod(X, response)
    ans <- matrix(NA_real_, 3L, 3L,
                  dimnames = list(pooled_methods, c("adjustment", "I_offset", "II")))
    for (method in pooled_methods) {
        Z <- weights[[method]]
        diagonal <- rowSums(Z * X)
        adjustment <- mean((pi - A) * (drop(Z %*% moments) - diagonal * response))
        squares <- if (method == "cloo") cloo_squares else NULL
        # The first-component kernel uses full-design weights. Only its two
        # endpoint responses are restricted to an arm in the CRE correction.
        ordered <- different * pair_cross_sum(X, Z, response, linear[[method]], squares)
        second <- 0
        for (a in seq_along(arms)) {
            ii <- arms[[a]]
            ordered <- ordered + same_increment[a] *
                pair_cross_sum(X, Z, response * (A == a - 1L), linear[[method]], squares)
            second <- second + length(ii)/n * (1 - arm_prob[a])/pair_prob[a, a] *
                bd_pair(Z[ii, , drop = FALSE], X[ii, , drop = FALSE] * observed[ii])
        }
        ans[method, ] <- c(adjustment, -pi * (1 - pi) * ordered/n, second)
    }
    ans
}

fit_cox <- function(d, ps) {
    methods <- c("lr", "ols", "dof", "loo", "cloo", "ploo", "oracle")
    pooled_methods <- c("cloo", "ploo", "oracle")
    fields <- c("theta", "se", "score_variance", "information")

    A <- d$A
    n <- length(A)
    counts <- tabulate(A + 1L, nbins = 2L)
    arm_prob <- counts/n
    pair_prob <- (tcrossprod(counts) - diag(counts))/(n * (n - 1))
    risk <- prepare_risk(d$time, d$status, A)
    pilot <- solve_roots(0, risk)
    stopifnot(pilot$ok, all(counts >= 2L))
    der <- derived_cox(pilot$theta, risk, A)
    observed <- ifelse(A == 1L, der$O1, der$O0)
    X <- scale(d$X[, seq_len(max(ps)), drop = FALSE], TRUE, FALSE)
    loo <- loo_fit(cbind(1, X), A, der$O0, der$O1, ps + 1L)
    group_score <- mean((2 * A - 1) * observed)
    adjusted <- c("ols", "loo", pooled_methods)
    blank <- matrix(0, length(ps), length(adjusted), dimnames = list(as.character(ps), adjusted))
    offsets <- correction <- second <- blank
    offsets[, "loo"] <- loo[, "u"] - group_score
    gamma <- numeric(length(ps))
    for (j in seq_along(ps)) {
        covariates <- X[, seq_len(ps[j]), drop = FALSE]
        ols <- shared_robin(covariates, A, der$O0, der$O1, list(score = 0, information = 0))
        offsets[j, "ols"] <- ols["u_ols"]
        correction[j, "ols"] <- ols["v_ols"]
        gamma[j] <- ols["gamma"]
        pooled <- cox_pooled(covariates, A, observed, arm_prob, pair_prob)
        offsets[j, pooled_methods] <- pooled[, "adjustment"]
        correction[j, pooled_methods] <- pooled[, "I_offset"]
        second[j, pooled_methods] <- pooled[, "II"]
    }

    roots <- solve_roots(as.vector(offsets), risk, start = pilot$theta)
    info <- matrix(roots$g, nrow = length(ps), dimnames = dimnames(offsets))
    first <- info + correction
    variance <- first + second
    variance[, "loo"] <- loo[, "v"]
    theta <- matrix(roots$theta, nrow = length(ps), dimnames = dimnames(offsets))
    ans <- array(NA_real_, c(length(ps), length(methods), length(fields)),
                 dimnames = list(as.character(ps), methods, fields))
    ans[, adjusted, "theta"] <- theta
    ans[, adjusted, "information"] <- info
    ans[, adjusted, "score_variance"] <- variance
    ans[, "lr", c("theta", "information", "score_variance")] <-
        rep(c(pilot$theta, pilot$g, pilot$g), each = length(ps))
    ans[, "dof", ] <- ans[, "ols", ]
    ans[, "dof", "score_variance"] <- gamma * ans[, "ols", "score_variance"]
    valid <- is.finite(ans[, , "theta"]) & is.finite(ans[, , "information"]) &
        ans[, , "information"] > 0 & is.finite(ans[, , "score_variance"]) &
        ans[, , "score_variance"] > 0
    ans[, , "se"][valid] <- sqrt(ans[, , "score_variance"][valid]/n)/ans[, , "information"][valid]
    ans
}
