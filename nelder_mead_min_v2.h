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

void nelder_mead_min_v2(int *n, double *Bvec, double *X, double *Fmin,
     double (*fminfn)(int*, double *, double **, int *, int *, double *, double **, int *, int),
          int *fail, double abstol, double intol, double **ex, double alpha, double bet,
             double gamm, int trace, int *fncount, int maxit, int *r, int *c, double *pars, double **prob_mat, int *npar, int g);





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
