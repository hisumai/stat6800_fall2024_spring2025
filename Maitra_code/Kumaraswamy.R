qKumaraswamy <- function(p, a, b) {
    (ifelse(p < 0 | p > 1, NaN, (1 - (1 - p)^(1 / b))^(1 / a)))
}

pKumaraswamy <- function(q, a, b) (1 - (1 - min(max(q, 0), 1)^a)^b)

dKumaraswamy <- function(x, a, b) {
    (a * b * min(max(x, 0), 1)^(a - 1) * (1 - min(max(x, 0), 1)^a)^(b - 1))
}

rKumaraswamy <- function(a, b, n) (qKumaraswamy(runif(n = n), a, b))

rKumaraswamyGaussiancopula <- function(n, a, b, Sigma) {
    p <- ncol(Sigma)

    x <- MASS::mvrnorm(n = n, mu = rep(0, p), Sigma = Sigma)

    X <- NULL
    for (i in 1:p) {
        X <- cbind(X, qKumaraswamy(p = pnorm(x[, i]), a = a[i], b = b[i]))
    }
    X
}


llhd.Kumaraswamy <- function(x, alpha, beta) {
    result <- (length(x) * (log(alpha) + log(beta)) + (alpha - 1) * sum(log(x)) + (beta - 1) * sum(log(1 - x^alpha)))
    cat("alpha = ",alpha,"beta = ",beta,"llhood marginal = ",result,"\n");
    result
}

negllhd.Kumaraswamy <- function(pars, X) {
    if (min(pars) <= 0) {
        Inf
    } else {
        -llhd.Kumaraswamy(x = X, alpha = pars[1], beta = pars[2])
    }
}
