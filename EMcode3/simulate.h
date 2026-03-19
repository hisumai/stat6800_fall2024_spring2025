
#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
//#include "marginal.h"
//#include "MLE_new_v1.h"
#include "array_sep25.h"
#include "findKswamyGaussCopula3DNMM1_v1.h"

//double **simulateData(double **data, int n, int col, double *alpha, double *beta, double *rho);

void matvec_product_gsl(gsl_matrix *mat, int *r, int *c, gsl_vector *vec, int *vec_size, gsl_vector *res, int *res_size, int low_tri);

void rMarginalGaussianCopula(double **data, int n, int col, double *a_vec, double *b_vec, double **R_mat);

void simulateData(double **data, int n, int col, double *alpha, double *beta, double *rho);

