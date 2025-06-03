
source(file="/home/user123/STAT6800_F24_Codes/Project/Maitra_code/Kumaraswamy.R",echo=TRUE)

#source("Kumaraswamy.R")

pKumaraswamy.n <- function(x, a, b) (1 - (1 - x^a)^b)

detcorr3mat <- function(rho12, rho13, rho23) ((1 - rho23^2) + rho12 * (rho13 * rho23 - rho12) + rho13 * (rho12 * rho23 - rho13))

invcorr3mat <- function(rho12, rho13, rho23) {
  invdet <- 1 / detcorr3mat(rho12, rho13, rho23)

  R11 <- (1 - rho23^2) * invdet
  R12 <- (rho13 * rho23 - rho12) * invdet
  R13 <- (rho12 * rho23 - rho13) * invdet
  R22 <- (1 - rho13^2) * invdet
  R23 <- (rho12 * rho13 - rho23) * invdet
  R33 <- (1 - rho12^2) * invdet

  matrix(c(R11, R12, R13, R12, R22, R23, R13, R23, R33), ncol = 3)
}

llhd3DKumaraswamyGaussiancopulas <- function(alphas, betas, rhos, X) {
  n <- nrow(X)

  detcorr <- detcorr3mat(rho12 = rhos[1], rho13 = rhos[2], rho23 = rhos[3])

  if (is.na(detcorr)) {
    cat(rhos, detcorr, log(detcorr), "\n")
  }

  invcorrminusI <- invcorr3mat(rho12 = rhos[1], rho13 = rhos[2], rho23 = rhos[3]) - diag(3)

  U <- cbind(
    pKumaraswamy.n(x = X[, 1], a = alphas[1], b = betas[1]),
    pKumaraswamy.n(x = X[, 2], a = alphas[2], b = betas[2]),
    pKumaraswamy.n(x = X[, 3], a = alphas[3], b = betas[3])
  )

  Z <- qnorm(U)

  # the copula part of the llhd function is calculated first
  llhd <- -n * log(detcorr) / 2 - sum(diag(invcorrminusI %*% crossprod(Z))) / 2
  # basically using trace(Z'(Rinv-I)Z) = trace((Rinv-I)ZZ')
  # in C we can use dsyrk from BLAS/LAPACK for crossprod()
  for (i in 1:3) {
    llhd <- llhd + llhd.Kumaraswamy(x = X[, i], alpha = alphas[i], beta = betas[i])
  }
  llhd
}

negllhd3DKumaraswamyGaussiancopulas <- function(pars, data) {
  alphas <- pars[1:3]
  betas <- pars[4:6]
  rhos <- pars[7:9]
  if (((min(c(alphas - 0.01, betas - 0.01, abs(rhos), detcorr3mat(rhos[1], rhos[2], rhos[3]) - 1e-5))) < 0) | (max(alphas / 10, betas / 10, abs(rhos)) >= 0.95)) {
    Inf
  } else {
    -llhd3DKumaraswamyGaussiancopulas(alphas = alphas, betas = betas, rhos = rhos, X = data)
  }
}

MLE.Kumaraswamy <- function(X) {
  init.pars <- c(1, 1)
  optim(par = init.pars, fn = negllhd.Kumaraswamy, X = X)
}

findMLE3D <- function(X) {
  # set up initial values

  init.pars <- rep(.1, 9)

  # initialize the alphas and betas using the marginals
  for (i in 1:3) init.pars[c(i, 3 + i)] <- MLE.Kumaraswamy(X = X[, i])$par

  cr <- cor(qnorm(cbind(
    pKumaraswamy.n(x = X[, 1], a = init.pars[1], b = init.pars[4]),
    pKumaraswamy.n(x = X[, 2], a = init.pars[2], b = init.pars[5]),
    pKumaraswamy.n(x = X[, 3], a = init.pars[3], b = init.pars[6])
  )))

  init.pars[7:9] <- c(cr[1, 2], cr[1, 3], cr[2, 3])

  cat(init.pars, "\n")
  cat(optim(par = init.pars, fn = negllhd3DKumaraswamyGaussiancopulas, data = X, control = list(maxit = 1e6, trace = FALSE, REPORT = 500))$par, "\n")
}
