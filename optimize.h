

#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include "compute.h"

// **** EM algorithm functions *******


void E_step(double **arr,int *r,int *c,double **par, double *pi, int g, double **pmat, int *npar,double **Rmat,double **Imat);

void M_step_1(double **prob_mat, double *pi, int *r, int g);

void M_step_2(double **data, double **prob_mat, double **par, int *r, int *c, int *npar, int g);




// **** End of EM algorithm functions *********


// ******** Maximum Likelihood Estimation (MLE) Single Component function ***********

void kmeans_MLE_CM(double **data,int *row,int *col,double *par,int *npar,int *n_mar,int *n_cop);


// ******** Maximum Likelihood Estimation (MLE) Single Component function ***********

