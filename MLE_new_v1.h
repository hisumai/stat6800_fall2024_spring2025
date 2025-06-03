#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include "marginal.h"
#include "compute.h"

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

void findMLE(double **data, int r, int c, int *npam, double *res_par);


