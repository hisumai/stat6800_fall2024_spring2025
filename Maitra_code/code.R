
#dir <- getwd()

#file1 <- "Kumaraswamy.R"
#file2 <- "findMLE3D.R"


#source("/home/user123/STAT6800_F24_Codes/Project/Maitra_code/Kumaraswamy.R")

source(file="/home/user123/STAT6800_F24_Codes/Project/Maitra_code/Kumaraswamy.R",echo=TRUE)

#source("/home/user123/STAT6800_F24_Codes/Project/Maitra_code/findMLE3D.R")

source(file="/home/user123/STAT6800_F24_Codes/Project/Maitra_code/findMLE3D.R",echo=TRUE)

simulate3D <- function(n, a, b, rhos) {
    rho1 <- rhos[1]
    rho2 <- rhos[2]
    rho3 <- rhos[3]

    Sigma <- diag(3)
    Sigma[1, 2] <- rho1 -> Sigma[2, 1]
    Sigma[1, 3] <- rho2 -> Sigma[3, 1]
    Sigma[2, 3] <- rho3 -> Sigma[3, 2]

    rKumaraswamyGaussiancopula(n, a = a, b = b, Sigma = Sigma)
}

alphas <- 1 + runif(3)
betas <- 1 + runif(3)
# simulate rhos from 4 N_3(0,I) to be PD but diverse.

cr <- cor(matrix(rnorm(12), nc = 3))
rhos <- c(cr[1, 2], cr[1, 3], cr[2, 3])

cat("alpha = ",alphas,"\n")
cat("betas = ",betas,"\n");
cat("Rhos = ",rhos,"\n");

X <- simulate3D(n = 10000, a = alphas, b = betas, rhos = rhos)

cat(alphas, betas, rhos, "\n")

findMLE3D(X = X)
