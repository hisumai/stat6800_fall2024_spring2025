## Simulation process from Gaussian Copula with Kumaraswamy distribution.

## Cited from Prof. Maitra's STAT501  course

qKumaraswamy <- function(p,a,b){
    (ifelse(p<0 | p>1,NaN,(1-(1-p)^(1/b))^(1/a))) 
}

rKumaraswamy_GaussianCopula<- function(n,p,par){

    if (length(par)<9 || p<3){
        stop("Parameter Vector must be of length 9 OR Number of columns (p) MUST BE 3\n")
    }
    else {

        a <- par[1:3]
            b <- par[4:6]
            rho <- par[7:9]

            Sigma <- diag(1,p,p)
            Sigma[1,2] = Sigma[2,1] = rho[1]
            Sigma[1,3] = Sigma[3,1] = rho[2]
            Sigma[2,3] = Sigma[3,2] = rho[3]

            x <- MASS::mvrnorm(n = n,mu = rep(0,p),Sigma=Sigma)

            res <- matrix(data = 0,nrow=n,ncol=p)

            for (i in 1:p){

                res[,i] <- qKumaraswamy(p=pnorm(x[,i]),a=a[i],b=b[i])

#res[,i] <- (res[,i]*255+1)/257

            }


        return(res)

    }
}



