/*
 * Header (.h) file used for functions declared in marginal.c source code file.
 *
 */




#include "header_files.h"
#include "constants.h"
#include "data_IO.h"

void qMarginal(double *p, double *res, int *p_len, double a, double b);

void pMarginal(double *q, double *res, int *q_len, double a, double b);

void dMarginal(double *x, double *res, int *x_len, double a, double b);

void rMarginal(double *res, int n, double a, double b);

//void rMarginalGaussianCopula(double **data, double **res, int n, int col, double *a_vec, double *b_vec, double **R_mat);
void rMarginalGaussianCopula(double **data, int n, int col, double *a_vec, double *b_vec, double **R_mat);

double llhood_Marginal(double *x, int *x_len, double a, double b);

double neg_llhood_Marginal(double *x, int *x_len, double *par);

double mle_marginal_optim_1(int npar, double *par, void *ex);

void mle_marginal_1(double *data, int len, double *res);

void matvec_product(double **mat, int *r, int *c, double *vec, int *vec_size, double *res, int *res_size);

void matvec_product_gsl(gsl_matrix *mat, int *r, int *c, gsl_vector *vec, int *vec_size, gsl_vector *res, int *res_size, int low_tri);

void print_value(double value);
