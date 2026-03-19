// Header file "compute.h" used by compute.c source file.


#ifndef COMPUTE_H
#define COMPUTE_H


#include "header_files.h"
#include "constants.h"
#include "data_IO.h"

//******************* MLE Single Component Functions


double logLikelihood_MLE(double *par,int *npar, double **arr, int *r, int *c,double **res,double *alpha, double *beta, double *rho, double **R, double **I);

void kumaraCdfMatrix_MLE(double **arr, int *r, int *c,double **res, double *a, int num_a, double *b,int num_b);

void norm_Inv_Matrix_MLE(int *r, int *c,double **res);

void determinant_MLE(double **arr,double *det, double *ln_det);

void inverse_MLE(double **arr,int *r, int *c, double **imat, gsl_matrix *result, double *det);

void ln_Marginal(double **arr,int *r,int *c,double *alpha, double *beta, double *marg_log);

void gauss_kernel_MLE(double **res, int *r, int *c,gsl_matrix *R_inv,double *gauss_res);
 
void kumaraCdfMatrix_gsl(gsl_matrix *arr, int *r, int *c, gsl_matrix *res,double *par);

void norm_Inv_Matrix_gsl(int *r, int *c,gsl_matrix *res);

void inverse_gsl(gsl_matrix *m, int *c, gsl_matrix *im);
 
void ln_Marginal_gsl(gsl_matrix *arr,int *r,int *c,double *par, double *marg_log);

void gauss_kernel_gsl(gsl_matrix *res, int *r, int *c,gsl_matrix *R,double *gauss_res);

double logLhood_gsl(double *par, gsl_matrix *arr, int *r, int *c,gsl_matrix *res, gsl_matrix *R, gsl_matrix *I);

void determinant_gsl(gsl_matrix *arr, int *c, double *ln_det);

double logLikelihood_1(int *npar, double *par, double **arr, int *r, int *c);

double logLikelihood_marg(int *npar, double *par, double **arr, int *r, int *c, int *np, double *par1);

double logLikelihood_cop(int *npar, double *par, double **arr, int *r, int *c, int *np, double *par1);



// ****** End of MLE Single Component Functions







// ***** EM algorithm functions *****


double comp_density(double *x, double *par, int *d, int *np, double **R, double **I,double *res_vector, double **Rmat_res, double *det, double *kum_res, double *gauss_res);

void kumaraCdfMatrix(double *arr, int *c, double *par,double *res);

void norm_Inv_Matrix(int *c,double *res);

void determinant(double **arr, double *det);

void inverse(double **arr,int *r, int *c, double **imat, double **res, double *det);

void kumaraCdfMatrix_1(double **arr, int *r, int *c,double **res, double *par);

void norm_Inv_Matrix_1(int *r, int *c,double **res);

void kumaraPDF(double *arr, int *c, double *par,double *res);

void gauss_kernel(double *arr, int *r, int *c, double **R, double *res, double *result);

void gauss_kernel_1(double **res, int *r, int *c, double **R_inv,double *gauss_res);

void ln_Marginal_1(double **arr,int *r,int *c,double *par, double *marg_log);

double logLikelihood_1_EM(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g);

double logLikelihood_2(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g);

double logLikelihood_EM(double **par, double **arr, int *r, int *c, double **prob_mat, int *npar, int g, double *pi, double **R, double **I);




// ****** End of EM algorithm functions.


#endif

