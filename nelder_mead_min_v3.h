#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<string.h>
#include"array.h"
#define big 1e+140

/*
void nelder_mead_min(int *n, double *Bvec, double *X, double *Fmin,
		     double (*fminfn)(int*, double *, double **, int *, int *), 
		     int *fail, double abstol, 
                     double intol, double **ex, double alpha, double bet, 
                     double gamm, int trace, int *fncount, int maxit, int *r, int *c);

*/

void nelder_mead_min_v3(int *n, double *Bvec, double *X, double *Fmin,
     double (*fminfn)(int*, double *, double **, int *, int *, int *, double *),
          int *fail, double abstol, double intol, double **ex, double alpha, double bet,
             double gamm, int trace, int *fncount, int maxit, int *r, int *c, int *npar, double *pars);


//nelder_mead_min(n_marg, par_marginal, final_marg, &fmin, logLikelihood_marg, &fail, abstol, reltol, matrix,alp, bet, gamma, trc, &fncnt, maxit,     row,col,par,npar)


//nelder_mead_min(n_cop, par_copula, final_copula, &fmin, logLikelihood_cop, &fail, abstol, reltol, matrix,alp, bet, gamma, trc, &fncnt, maxit,row,col,par,npar);

//double logLikelihood_marg(int *npar, double *par, double **arr, int *r, int *c, int *np, double *par1);

//double logLikelihood_cop(int *npar, double *par, double **arr, int *r, int *c, int *np, double *par1);

/* int n               = number of parameters
   double *Bvec        = initial values (pointer to 1-D array of n elements)
   double *X           = final value (pointer to 1-D array of n elements)
   double *Fmin        = value at located minimum
   double fminfn       = objective function
   int fail            = 1 if no convergence in maximum number of iterations
   const double abstol = 1e-16;
   const double reltol = 1e-8;
   void *ex            = pointer to external data (perhaps as a struct)
   const double alpha  = 1.0 default,  reflection factor
   const double beta   = 0.5 default, contraction factor 
   const double gamm   = 2.0 default, expansion factor 
   const int trace     = 0; default, tracing on if 1.
   int fncount         = number of function evaluations/iterations
   int maxit           = maximum number of iterations  */
