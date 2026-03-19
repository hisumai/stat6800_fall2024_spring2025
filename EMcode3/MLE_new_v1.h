// Header file used by MLE_new_v1.c source code.

// MLE_new_v1.h

#ifndef MLE_NEW_V1_H
#define MLE_NEW_V1_H

#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
//#include "marginal.h"
#include "compute.h"

typedef struct realdata{
    int n;
    int col;
    double **x;
    double *xvec;
    int *np;
    int npar;
    double *par;
    double **pmat;
    int group;
} RealData;

void pMarginal_n(double *q, double *res, int *q_len, double a, double b);

double det_corrMat(double *par, int *npar);

void inv_corrMat(double **res, int r, int c, double *par, int *npar);

double lhood_marginal_copula(double **data, int r, int c, double *alpha, double *beta, double *rho);

double min_vec(double *vec, int *size);

double max_vec(double *vec, int *size);

int chk_constraint(double *a, double *b, double *rho, int npar);

double neg_lhood_marginal_copula_optim(int npar, double *par, void *ex);

double neg_lhood_marginal_copula(double *par, int *npar, int r, int c, double **data);

double mle_marginal_optim(int npar, double *par, void *ex);

void mle_marginal(double *data, int len, double *res);

void mle_marginal_new1(double *data, int len, double *res);

double mean(double *vec, int *size);

double var_sum(double *vec, int *size, double mean);

double cov_sum(double *vec1, int *size1, double *vec2, int *size2, double mean1, double mean2);

double cor(double *vec1, int *size1, double *vec2, int *size2);

double marg_copula_func(const gsl_vector *v, void *params);

int gsl_marg_copula_func(void *ex, double *res);

double marginal_func(const gsl_vector *v, void *params);

int gsl_marginal_func(double *data,int len, double *res);

void findMLE(double **data, int r, int c, int *npam, double *res_par, double *res_init_par);

void findMLE_gsl1(double **data, int r, int c, int *npam, double *res_par, double *res_init_par);

void findMLE_new1(double **data, int r, int c, int *npam, double *res_par, double *res_init_par);

#endif
