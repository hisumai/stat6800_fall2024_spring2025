
/*

To compile:

gcc -o MLE_STAT6800proj_v3 MLE_STAT6800proj_v3.c nelder_mead_min_v0.o nelder_mead_min_v1.o nelder_mead_min_v3.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

OR

// Memory Leaks check
gcc -o MLE_STAT6800proj_v3 MLE_STAT6800proj_v3.c nelder_mead_min_v0.o nelder_mead_min_v1.o nelder_mead_min_v3.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -O3 -fsanitize=address -fno-omit-frame-pointer

OR

valgrind --tool=memcheck --leak-check=yes --show-reachable=yes --num-callers=20  --track-fds=yes --track-origins=yes -v ./MLE_STAT6800proj_v3

gcc -o MLE_STAT6800proj_v3 MLE_STAT6800proj_v3.c nelder_mead_min.o nelder_mead_min_v1.o nelder_mead_min_v3.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -O3

OR


To compile: gcc -o MLE_STAT6800proj_v3 MLE_STAT6800proj_v3.c nelder_mead_min_v1.o nelder_mead_min_v3.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -O3

OR, alternate:

gcc -o MLE_STAT6800proj_v3 MLE_STAT6800proj_v3.c nelder_mead_min.o nelder_mead_min_v3.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -O3

To execute: ./MLE_STAT6800proj_v3


*/

/*
9th-10th May'25.


Using original Nelder-Mead function, I got the following warnings.

 gcc -c nelder_mead_min.c -Wall -Wextra -pedantic -std=c17 -lm -O3 -g
In file included from nelder_mead_min.c:44:
nelder_mead_min.c: In function ‘nelder_mead_min’:
array.h:138:46: warning: comparison of integer expressions of different signedness: ‘size_t’ {aka ‘long unsigned int’} and ‘int’ [-Wsign-compare]
  138 |     for (ARRAY_H2RESERVED=0; ARRAY_H2RESERVED<(m); ARRAY_H2RESERVED++) {     \
      |                                              ^
array.h:202:29: note: in expansion of macro ‘MAKE_2ARRAY’
  202 | #define MAKE_MATRIX(a,m,n)  MAKE_2ARRAY(a,m,n)
      |                             ^~~~~~~~~~~
nelder_mead_min.c:90:5: note: in expansion of macro ‘MAKE_MATRIX’
   90 |     MAKE_MATRIX(P,n+1,n+2);
      |     ^~~~~~~~~~~
nelder_mead_min.c:166:21: warning: ‘%5d’ directive writing between 5 and 10 bytes into a region of size 6 [-Wformat-overflow=]
  166 |      sprintf(tstr, "%5d", funcount);
      |                     ^~~
nelder_mead_min.c:166:20: note: directive argument in the range [1, 2147483647]
  166 |      sprintf(tstr, "%5d", funcount);
      |                    ^~~~~
nelder_mead_min.c:166:6: note: ‘sprintf’ output between 6 and 11 bytes into a destination of size 6
  166 |      sprintf(tstr, "%5d", funcount);
      |      ^~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	  
	  
And, from the calling function (i.e. "MLE_STAT6800proj_v3.c"),  I got the following warning because the objective function requires sample size to be pointer, whereas in the original Nelder-Mead function the argument is "int n" not (int * n).

MLE_STAT6800proj_v3.c: In function ‘main’:
MLE_STAT6800proj_v3.c:1769:44: warning: passing argument 5 of ‘nelder_mead_min’ from incompatible pointer type [-Wincompatible-pointer-types]
 1769 |  nelder_mead_min(*npar, par, final, &fmin, logLikelihood_1, &fail, abstol, reltol, Y_dat,
      |                                            ^~~~~~~~~~~~~~~
      |                                            |
      |                                            double (*)(int *, double *, double **, int *, int *)
In file included from MLE_STAT6800proj_v3.c:46:
nelder_mead_min.h:9:17: note: expected ‘double (*)(int,  double *, void *)’ but argument is of type ‘double (*)(int *, double *, double **, int *, int *)’
    9 |        double (*fminfn)(int, double *, void *),
      |        ~~~~~~~~~^~~~~~~~~~~~~~~~~~~~~~~~~~~~~~	  
	  
Finally, on running the code with the original Nelder-Mead function, I got the following error at the beginning of the maximization process.

Segmentation fault (core dumped)

*/





/*
Output using Nelder-Mead C code: MLE Output of 9 parameters using Snedecor Mural Image Dataset.

sol[0] = 0.184810 sol[1] = 0.397046 sol[2] = 0.426236 sol[3] = 0.874712 sol[4] = 0.708043 sol[5] = 0.553045 sol[6] = -0.193505 sol[7] = -0.967325 sol[8] = 0.233445 min value = -25815.667744

Final Output of MLE Code on April 14, 2025 after modification of the inverse and determinant functions:

sol[0] = 0.184810 sol[1] = 0.397046 sol[2] = 0.426236 sol[3] = 0.874712 sol[4] = 0.708043 sol[5] = 0.553045 sol[6] = -0.967325 sol[7] = 0.233445 sol[8] = -0.193505 min value = -86810.896498

*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_cdf.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_cblas.h>
#include <gsl/gsl_multimin.h>
#include"nelder_mead_min_v1.h"
#define MAX_LINE_LENGTH 1024
#include <unistd.h>
#define N_COPULA 3 // Number of Copula Distribution Parameters
#define N_MARGINAL 6 // Number of Marginal Distribution Parameters
#include"nelder_mead_min_v3.h"
#include <time.h>
#include "nelder_mead_min.h"

// **** Function Declarations ********

static inline void checkDim(const char *file_path, int *r, int *c);

static inline void createMatrix(const char *file_path,double **arr);

static inline void printMatrix(double **arr, int *nrow,int *r, int *c, int tail);

static inline void printVector(double *arr,int *size);

static inline double logLikelihood(double *par,int *npar, double **arr, int *r, int *c,double **res,double *alpha, double *beta, double *rho, double **R, double **I);

static inline void kumaraCdfMatrix(double **arr, int *r, int *c,double **res, double *a, int num_a, double *b,int num_b);

static inline void norm_Inv_Matrix(int *r, int *c,double **res);

static inline void gen_Diag_Mat(double **mat, int *r, int *c,int x);

//static inline void determinant(double **arr,int *r, int *c, double *det, double *ln_det);
static inline void determinant(double **arr,double *det, double *ln_det);

//static inline void inverse(double **arr,int *r, int *c, double **imat, gsl_matrix *result);
//static inline void inverse(double **arr,int *r, int *c, double **imat, double **result, double *det);  
static inline void inverse(double **arr,int *r, int *c, double **imat, gsl_matrix *result, double *det);

static inline void ln_Marginal(double **arr,int *r,int *c,double *alpha, double *beta, double *marg_log);

static inline void gauss_kernel(double **res, int *r, int *c,gsl_matrix *R_inv,double *gauss_res);
 
static inline void kumaraCdfMatrix_gsl(gsl_matrix *arr, int *r, int *c, gsl_matrix *res,double *par);

static inline void norm_Inv_Matrix_gsl(int *r, int *c,gsl_matrix *res);

static inline void gen_Diag_Mat_gsl(gsl_matrix *mat, int *r, int *c,int x);

static inline  void inverse_gsl(gsl_matrix *m, int *c, gsl_matrix *im);
 
static inline void ln_Marginal_gsl(gsl_matrix *arr,int *r,int *c,double *par, double *marg_log);

static inline void gauss_kernel_gsl(gsl_matrix *res, int *r, int *c,gsl_matrix *R,double *gauss_res);

static inline  double logLhood_gsl(double *par, gsl_matrix *arr, int *r, int *c,gsl_matrix *res, gsl_matrix *R, gsl_matrix *I);

static inline void Copy_Matrix_Data(double **source, gsl_matrix *src, double **dest, gsl_matrix *destMat, int *r, int *c);

static inline void printVector_gsl(gsl_vector *arr,int *size);

static inline void printMatrix_gsl(gsl_matrix *arr, int *nrow,int r, int *c, int tail);

static inline void determinant_gsl(gsl_matrix *arr, int *c, double *ln_det);

static inline double logLikelihood_1(int *npar, double *par, double **arr, int *r, int *c);

static inline void copyVector(double *src, int *num_src, int start_src, double *dest, int *num_dest, int start_dest);

double logLikelihood_marg(int *npar, double *par, double **arr, int *r, int *c, int *np, double *par1);

double logLikelihood_cop(int *npar, double *par, double **arr, int *r, int *c, int *np, double *par1);

double logLikelihood_0(int num_par, double *par, void *ex);

double logLikelihood_marg_0(int num_par, double *par, void *ex);

double logLikelihood_cop_0(int num_par, double *par, void *ex);



// *** End of Function Declarations *****


// **** Structure Definition ***

 typedef struct realdata {
	int n;
	int col;
	double **x;
	int *np;
	double *par;
} RealData;


// ****** End of Structure Definition ******




// **** Functional Definitions ****

void kumaraCdfMatrix(double **arr, int *r, int *c,double **res, double *a, int num_a, double *b,int num_b){
  if (((*c)!=(num_a)) || ((*c)!=(num_b))){
    printf("Wrong number of alpha or beta parameters with number of columns in Data Matrix.\n");
    return;
  }
  for (int i = 0;i<(*r);i++){
    for (int j = 0;j<(*c);j++){
      res[i][j] = 1 - pow((1 - pow(arr[i][j],a[j])),b[j]);
    }
  }
  return;
}

void norm_Inv_Matrix(int *r, int *c,double **res){
  for (int i = 0;i<(*r);i++){
    for (int j = 0;j<(*c);j++){
      //res[i][j] = gsl_cdf_gaussian_Pinv(arr[i][j], 1.0);
      res[i][j] = gsl_cdf_gaussian_Pinv(res[i][j], 1);
      //res[i][j] = gsl_cdf_ugaussian_Pinv(res[i][j]);
    }
  }
  return;
  
}

void gen_Diag_Mat(double **mat, int *r, int *c,int x){
  if (*r != *c){
    printf("Unequal Rows vs Columns; Matrix has to be Square Matrix.\n");
    return;
  }
  for (int i = 0;i<(*r);i++){
    for (int j = 0;j<(*c);j++){
      if (i==j){
        mat[i][j] = x;
      } else {
        mat[i][j] = 0;
      }  
    }
    
  }
  return;
}

// 3x3 Matrix Determinant.
//void determinant(double **arr,int *r, int *c, double *det, double *ln_det){
void determinant(double **arr,double *det, double *ln_det){  


*det = arr[0][0]*(arr[1][1]*arr[2][2]-arr[1][2]*arr[2][1]) - arr[0][1]*(arr[1][0]*arr[2][2]-arr[1][2]*arr[2][0]) + arr[0][2]*(arr[1][0]*arr[2][1]-arr[1][1]*arr[2][0]);




*ln_det = log(fabs(*det));

/*
//double det=0.0, log_det=0.0;
  
  gsl_matrix *m = gsl_matrix_alloc(*r, *c);
  //gsl_matrix *m1 = gsl_matrix_alloc(*r, *c);
  if (m==NULL){
    printf("Matrix (m) pointer within determinant function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
    return;
  }
  
  
  for (int i = 0; i <(*r); i++){
    for (int j = 0; j <(*c); j++){
      gsl_matrix_set(m, i, j, arr[i][j]);
  }
}
  //Copying matrix m to matrix m1.
  //gsl_matrix_memcpy(m1,m);
  
  for (int i = 0; i < (*r); i++) { 
    for (int j = 0; j < (*c); j++){
      printf ("m(%d,%d) = %g\n", i, j,
              gsl_matrix_get(m, i, j));
    }
  }
  
  gsl_permutation *p = gsl_permutation_alloc(*c);
  if (p==NULL){
    printf("Permutation vector (p) pointer within determinant function (using gsl_permutation) is NULL; Memory allocation error; Exit Failure\n");
    return;
  }
  
  int signum;
  
  // Perform LU decomposition
  gsl_linalg_LU_decomp(m, p, &signum);
  
  //gsl_matrix_fprintf(stdout, m1, "%f");
  
  printf("Signum = %d\n",signum);
  
  // Calculate the determinant
  *det = gsl_linalg_LU_det(m, signum);
  *ln_det = gsl_linalg_LU_lndet(m);
  
  gsl_permutation_free(p);
  p=NULL;
  //gsl_matrix_free(m1);
  gsl_matrix_free(m);
  m=NULL;

*/

return;
}

// Inverse and Inverse - Identity of a 3x3 Matrix.
//void inverse(double **arr,int *r, int *c, double **imat, gsl_matrix *result){
//void inverse(double **arr,int *r, int *c, double **imat, double **result, double *det){  
 void inverse(double **arr,int *r, int *c, double **imat, gsl_matrix *result, double *det){ 

double **res = (double **)malloc((*r) * sizeof(double *));
    if (res==NULL){
      printf("Result Inverse Matrix of R pointer NULL; Memory allocation error; Exit Failure\n");
      return;
    }
    for (int i = 0; i < (*r); i++) {
      res[i] = (double *)malloc((*c) * sizeof(double));
      if (res[i]==NULL){
        printf("Result Inverse Matrix of R pointer Row(=%d) NULL; Memory allocation error; Exit Failure\n",i);
        return;
      }
    } 


res[0][0] = arr[1][1]*arr[2][2] - arr[1][2]*arr[2][1];
res[0][1] = (-1)*(arr[0][1]*arr[2][2] - arr[0][2]*arr[2][1]);
res[0][2] = arr[0][1]*arr[1][2] - arr[0][2]*arr[1][1];
res[1][0] = (-1)*(arr[1][0]*arr[2][2]-arr[1][2]*arr[2][0]);
res[1][1] = arr[0][0]*arr[2][2] - arr[0][2]*arr[2][0];
res[1][2] = (-1)*(arr[0][0]*arr[1][2]-arr[0][2]*arr[1][0]);
res[2][0] = arr[1][0]*arr[2][1] - arr[1][1]*arr[2][0];
res[2][1] = (-1)*(arr[0][0]*arr[2][1] - arr[0][1]*arr[2][0]);
res[2][2] = arr[0][0]*arr[1][1] - arr[0][1]*arr[1][0];
  
  for (int i = 0; i <(*r); i++){
    for (int j = 0; j <(*c); j++){
      res[i][j] /= (*det);
     // res[i][j] -= imat[i][j];  
    }
  }

//printf("Inverse of R\n");
//printMatrix(res, r,r,c, 0);
 
for (int i = 0; i <(*r); i++){ 
 for (int j = 0; j <(*c); j++){       
 res[i][j] -= imat[i][j];  
 }      
 }
//printf("R^-1 - Identity Matrix\n");
//printMatrix(res, r,r,c, 0);


for (int i = 0; i <(*r); i++){
for (int j = 0; j <(*c); j++){
gsl_matrix_set(result,i,j,res[i][j]);
}
}

//printf("R^-1 - Identity Matrix from inverse function\n");
//gsl_matrix_fprintf(stdout, result,"%f");

for (int i = 0; i < (*c); i++) {
      free(res[i]);
      res[i]=NULL;
    }
    free(res);
    res=NULL; 

/*
  gsl_matrix *m = gsl_matrix_alloc(*r, *c);
  if (m==NULL){
    printf("Matrix (m) pointer within inverse function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
    return;
  }
  gsl_matrix *im = gsl_matrix_alloc(*r, *c);
  if (im==NULL){
    printf("Identity Matrix (im) pointer within inverse function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
    return;
  }
  
  for (int i = 0; i <(*r); i++){
    for (int j = 0; j <(*c); j++){
      gsl_matrix_set(m, i, j, arr[i][j]);
      gsl_matrix_set(im, i, j, imat[i][j]);
    }
  }
  
  
  
  // for (int i = 0; i < (*r); i++) { 
  //   for (int j = 0; j < (*c); j++){
  //     printf ("m(%d,%d) = %g\n", i, j,
  //             gsl_matrix_get(m, i, j));
  //   }
  // }
  
  //gsl_permutation *p = gsl_permutation_alloc(*c);
 // if (p==NULL){
 //   printf("Permutation Vector (p) pointer within inverse function (using gsl_permutation) is NULL; Memory allocation error; Exit Failure\n");
 //   return;
 // }
  
  // Calculate the Inverse.
          //gsl_linalg_LU_invert(m, p, result);
  
    gsl_linalg_cholesky_decomp1(m);
    gsl_linalg_cholesky_invert(m);

  printf("R-inverse\n");
  gsl_matrix_fprintf(stdout, m, "%f");
  
//Calcuate difference between R^-1 and Identity
  gsl_matrix_sub(m, im);
  
  printf("R-inverse - Identity Matrix\n");
  gsl_matrix_fprintf(stdout, m, "%f");
  

gsl_matrix_memcpy(result, m);
  
  //gsl_permutation_free(p);
  //p=NULL;
  gsl_matrix_free(im);
  im=NULL;
  gsl_matrix_free(m);
  m=NULL;
*/

  return;
}

void ln_Marginal(double **arr,int *r,int *c,double *alpha, double *beta, double *marg_log){
  double temp = 0;
  for (int i = 0;i<(*c);i++){
    temp += log(alpha[i]*beta[i]);
  }
  
  *marg_log = (*r) * temp;
  
  for (int i = 0;i<(*r);i++){
    temp = 0;
    for (int j = 0;j<(*c);j++){
      temp += (alpha[j]-1)*log(arr[i][j]) + (beta[j]-1)*log(1-pow(arr[i][j],alpha[j]));
    }
    *marg_log += temp;
  }
  //printf("Marginal Distribution log-vaue=%f\n",*marg_log);
  return;
}


void gauss_kernel(double **res, int *r, int *c,gsl_matrix *R_inv,double *gauss_res){
  *gauss_res=0;
  double temp,sum=0, **tmp1 = (double **)malloc(sizeof(double *)*(*r));
  if (tmp1==NULL){
    printf("Temporary pointer 1 (tmp1) within gauss_kernel function is NULL; Memory allocation error; Exit Failure\n");
    return;
  }
for (int i = 0; i < (*r); i++) {
      tmp1[i] = (double *)malloc((*c) * sizeof(double));
      if (tmp1[i]==NULL){
        printf("Temporary pointer 1 (tmp1) within gauss_kernel function Row(=%d) NULL; Memory allocation error; Exit Failure\n",i);
        return;
      }
    }


for (int i = 0 ;i<(*r);i++){
for (int k = 0; k<(*c);k++){
temp = 0.0;
for (int j = 0 ;j<(*c);j++){
temp += res[i][j]*gsl_matrix_get(R_inv,j,k);
}
tmp1[i][k] = temp;
}
}

//temp=0.0;
for (int i = 0;i<(*r);i++){
temp=0.0;
for (int j = 0;j<(*c);j++){
temp += tmp1[i][j]*res[i][j];
}
sum += temp;
}

*gauss_res = sum;

/*
  for (int i = 0;i<(*r);i++){
    temp = 0;
    for (int j = 0;j<(*c);j++){
      tmp1[j] = (res[i][0]*gsl_matrix_get(R_inv,0,j))+(res[i][1]*gsl_matrix_get(R_inv,1,j))+(res[i][2]*gsl_matrix_get(R_inv,2,j));
      temp += (tmp1[j])*(res[i][j]);
    }
    *gauss_res += temp;
  }
*/  


for (int i = 0; i < (*r); i++) {
      free(tmp1[i]);
      tmp1[i]=NULL;
    }
  free(tmp1);
  tmp1=NULL;
  return;
}


double logLikelihood_cop_0(int num_par, double *par, void *ex){
	
	RealData *ex1 = (RealData *)ex;

int *r = &ex1->n, *c = &ex1->col, *npar = &num_par, *np1=ex1->np;
double **arr=ex1->x, *par1 = ex1->par, log_Lhood;
	
	log_Lhood = logLikelihood_cop(npar, par, arr, r, c, np1, par1);
	
	r = NULL;c=NULL;npar=NULL;np1=NULL;arr=NULL;par1=NULL;
	
	return log_Lhood;
}

double logLikelihood_cop(int *npar, double *par, double **arr, int *r, int *c, int *np, double *par1){


for (int i = 0;i<(*npar);i++){                                                                                                   
 if (par[i]<=-0.9 || par[i]>=0.9){
return INFINITY;
}
}


double **R = (double **)malloc((*c) * sizeof(double *));
    if (R==NULL){
      printf("Coorelation Matrix R pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      R[i] = (double *)malloc((*c) * sizeof(double));
      if (R[i]==NULL){
        printf("Correlation Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

double *alpha = (double *)malloc(sizeof(double)*(*c));
    if (alpha==NULL){
      printf("Alpha Parameter vector (alpha) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    double *beta = (double *)malloc(sizeof(double)*(*c));
    if (beta==NULL){
      printf("Beta Parameter vector (beta) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }


double **res = (double **)malloc((*r) * sizeof(double *));
    if (res==NULL){
      printf("Result Matrix (res) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*r); i++) {
      res[i] = (double *)malloc((*c) * sizeof(double));
      if (res[i]==NULL){
        printf("Result Matrix (res) Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

double **I = (double **)malloc((*c) * sizeof(double *));
    if (I==NULL){
      printf("Identity Matrix I pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      I[i] = (double *)malloc((*c) * sizeof(double));
      if (I[i]==NULL){
        printf("Identity Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

for (int i = 0;i<((*np)-(*npar));i++){
    if (i<3){
      alpha[i] = par1[i];
    } else {
      beta[i-3] = par1[i];
    } 
  }

kumaraCdfMatrix(arr, r,c,res, alpha, 3, beta,3);
norm_Inv_Matrix(r, c,res);
 gen_Diag_Mat(R,c,c,1);
R[0][1] = R[1][0] = par[0];
R[0][2] = R[2][0] = par[1];
R[1][2] = R[2][1] = par[2];
gen_Diag_Mat(I,c,c,1);
double *det = (double *)malloc(sizeof(double));
  if (det==NULL){
    printf("Determinant (det) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *det=0;
  double *ln_det = (double *)malloc(sizeof(double));
  if (ln_det==NULL){
    printf("Log of Determinant (ln_det) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *ln_det=0;
// determinant(R,c,c,det,ln_det);
determinant(R,det,ln_det);

printf("Determinant of R from logLikelihood_cop function = %f\n",*det);
printf("Natural Logarithm of R from logLikelihood_cop function = %f\n",*ln_det);


gsl_matrix *R_inv_I = gsl_matrix_alloc(*c, *c);
if (R_inv_I==NULL){
    printf("R-inverse minus Identity Matrix (R_inv_I) pointer within Likelihood function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
//inverse(R,c,c,I,R_inv_I);
inverse(R,c,c,I,R_inv_I,det);

double * marg_log = (double *)malloc(sizeof(double));
if (marg_log==NULL){
    printf("Logarithm of Marginal Distribution (marg_log) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
ln_Marginal(arr,r,c,alpha,beta,marg_log);
printf("Logarithm of Marginal distribution = %f\n",*marg_log);


double * gauss_k_res = (double *)malloc(sizeof(double));
if (gauss_k_res==NULL){
    printf("Gaussian Kernel Result (gauss_k_res) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
 gauss_kernel(res,r,c, R_inv_I,gauss_k_res);
printf("Sum total of Gaussian Kernel = %f\n",*gauss_k_res);


double lhood;
 //lhood = ((-1)*(*r/2.0)*(*ln_det)) - (1.0/2.0)*(*gauss_k_res) + (*marg_log);
lhood = ((-1)*(*r/2.0)*(*ln_det)) - (1.0/2.0)*(*gauss_k_res);
printf("Log-Likelihood value from logLikelihood_cop function = %f\n",lhood);

free(gauss_k_res);
  gauss_k_res=NULL;
  free(marg_log);
  marg_log=NULL;
  free(det);
  det=NULL;
  free(ln_det);
  ln_det=NULL;
  gsl_matrix_free(R_inv_I);
  R_inv_I=NULL;
for (int i = 0; i < (*r); i++) {
      free(res[i]);
      res[i]=NULL;
    }
    free(res);
    res=NULL;
    free(beta);
    beta=NULL;
    free(alpha);
    alpha=NULL;
for (int i = 0; i < (*c); i++) {
      free(I[i]);
      I[i]=NULL;
    }
    free(I);
    I=NULL;
    for (int i = 0; i < (*c); i++) {
      free(R[i]);
      R[i] = NULL;
    }
    free(R);
    R=NULL;
 return ((-1)*lhood);
}


double logLikelihood_marg_0(int num_par, double *par, void *ex){
	
	RealData *ex1 = (RealData *)ex;

int *r = &ex1->n, *c = &ex1->col, *npar = &num_par, *np1=ex1->np;
double **arr=ex1->x, *par1 = ex1->par, log_Lhood;
	
	log_Lhood = logLikelihood_marg(npar, par, arr, r, c, np1, par1);
	
	r = NULL;c=NULL;npar=NULL;np1=NULL;arr=NULL;par1=NULL;
	
	return log_Lhood;
}

double logLikelihood_marg(int *npar, double *par, double **arr, int *r, int *c, int *np, double *par1){


for (int i = 0;i<(*npar);i++){                                                                                                   
 if (par[i]<1){
return INFINITY;
}
}


double **R = (double **)malloc((*c) * sizeof(double *));
    if (R==NULL){
      printf("Coorelation Matrix R pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      R[i] = (double *)malloc((*c) * sizeof(double));
      if (R[i]==NULL){
        printf("Correlation Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

double *alpha = (double *)malloc(sizeof(double)*(*c));
    if (alpha==NULL){
      printf("Alpha Parameter vector (alpha) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    double *beta = (double *)malloc(sizeof(double)*(*c));
    if (beta==NULL){
      printf("Beta Parameter vector (beta) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }


double **res = (double **)malloc((*r) * sizeof(double *));
    if (res==NULL){
      printf("Result Matrix (res) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*r); i++) {
      res[i] = (double *)malloc((*c) * sizeof(double));
      if (res[i]==NULL){
        printf("Result Matrix (res) Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

double **I = (double **)malloc((*c) * sizeof(double *));
    if (I==NULL){
      printf("Identity Matrix I pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      I[i] = (double *)malloc((*c) * sizeof(double));
      if (I[i]==NULL){
        printf("Identity Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

for (int i = 0;i<(*npar);i++){
    if (i<3){
      alpha[i] = par[i];
    } else {
      beta[i-3] = par[i];
    } 
  }

kumaraCdfMatrix(arr, r,c,res, alpha, 3, beta,3);
norm_Inv_Matrix(r, c,res);
 gen_Diag_Mat(R,c,c,1);
R[0][1] = R[1][0] = par1[(*npar)];
R[0][2] = R[2][0] = par1[(*npar)+1];
R[1][2] = R[2][1] = par1[(*npar)+2];
gen_Diag_Mat(I,c,c,1);
double *det = (double *)malloc(sizeof(double));
  if (det==NULL){
    printf("Determinant (det) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *det=0;
  double *ln_det = (double *)malloc(sizeof(double));
  if (ln_det==NULL){
    printf("Log of Determinant (ln_det) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *ln_det=0;
// determinant(R,c,c,det,ln_det);
determinant(R,det,ln_det);

printf("Determinant of R from logLikelihood_marg function = %f\n",*det);
printf("Natural Logarithm of R from logLikelihood_marg function = %f\n",*ln_det);


gsl_matrix *R_inv_I = gsl_matrix_alloc(*c, *c);
if (R_inv_I==NULL){
    printf("R-inverse minus Identity Matrix (R_inv_I) pointer within Likelihood function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
//inverse(R,c,c,I,R_inv_I);
inverse(R,c,c,I,R_inv_I,det);

double * marg_log = (double *)malloc(sizeof(double));
if (marg_log==NULL){
    printf("Logarithm of Marginal Distribution (marg_log) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
ln_Marginal(arr,r,c,alpha,beta,marg_log);
printf("Logarithm of Marginal distribution = %f\n",*marg_log);


double * gauss_k_res = (double *)malloc(sizeof(double));
if (gauss_k_res==NULL){
    printf("Gaussian Kernel Result (gauss_k_res) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
 gauss_kernel(res,r,c, R_inv_I,gauss_k_res);
printf("Sum total of Gaussian Kernel = %f\n",*gauss_k_res);


double lhood;
 lhood = ((-1)*(*r/2.0)*(*ln_det)) - (1.0/2.0)*(*gauss_k_res) + (*marg_log);

printf("Log-Likelihood value from logLikelihood_marg function = %f\n",lhood);

free(gauss_k_res);
  gauss_k_res=NULL;
  free(marg_log);
  marg_log=NULL;
  free(det);
  det=NULL;
  free(ln_det);
  ln_det=NULL;
  gsl_matrix_free(R_inv_I);
  R_inv_I=NULL;
for (int i = 0; i < (*r); i++) {
      free(res[i]);
      res[i]=NULL;
    }
    free(res);
    res=NULL;
    free(beta);
    beta=NULL;
    free(alpha);
    alpha=NULL;
for (int i = 0; i < (*c); i++) {
      free(I[i]);
      I[i]=NULL;
    }
    free(I);
    I=NULL;
    for (int i = 0; i < (*c); i++) {
      free(R[i]);
      R[i] = NULL;
    }
    free(R);
    R=NULL;
 return ((-1)*lhood);
}


// Used by original nelder_mead function (nelder_mead_min.c) file.
double logLikelihood_0(int num_par, double *par, void *ex){

RealData *ex1 = (RealData *)ex;

int *r = &ex1->n, *c = &ex1->col, *npar = &num_par;
double **arr=ex1->x;


for (int i = 0;i<(*npar);i++){
if (i<6 && par[i]<1){
return INFINITY;
}
else if (i>=6 && (par[i]<=-0.9 || par[i]>=0.9)){
return INFINITY;
}
} 


double **R = (double **)malloc((*c) * sizeof(double *));
    if (R==NULL){
      printf("Coorelation Matrix R pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      R[i] = (double *)malloc((*c) * sizeof(double));
      if (R[i]==NULL){
        printf("Correlation Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

double *alpha = (double *)malloc(sizeof(double)*(*c));
    if (alpha==NULL){
      printf("Alpha Parameter vector (alpha) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    double *beta = (double *)malloc(sizeof(double)*(*c));
    if (beta==NULL){
      printf("Beta Parameter vector (beta) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    double *rho = (double *)malloc(sizeof(double)*(*c));
    if (rho==NULL){
      printf("Rho Parameter vector (rho) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }

double **res = (double **)malloc((*r) * sizeof(double *));
    if (res==NULL){
      printf("Result Matrix (res) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*r); i++) {
      res[i] = (double *)malloc((*c) * sizeof(double));
      if (res[i]==NULL){
        printf("Result Matrix (res) Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

double **I = (double **)malloc((*c) * sizeof(double *));
    if (I==NULL){
      printf("Identity Matrix I pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      I[i] = (double *)malloc((*c) * sizeof(double));
      if (I[i]==NULL){
        printf("Identity Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

for (int i = 0;i<(*npar);i++){
    if (i<3){
      alpha[i] = par[i];
    } else if (i<6){
      beta[i-3] = par[i];
    } else {
      rho[i-6] = par[i];
    }
  }

kumaraCdfMatrix(arr, r,c,res, alpha, 3, beta,3);
norm_Inv_Matrix(r, c,res);
 gen_Diag_Mat(R,c,c,1);
R[0][1] = R[1][0] = rho[0];
R[0][2] = R[2][0] = rho[1];
R[1][2] = R[2][1] = rho[2];
gen_Diag_Mat(I,c,c,1);

double *det = (double *)malloc(sizeof(double));
  if (det==NULL){
    printf("Determinant (det) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *det=0;
  double *ln_det = (double *)malloc(sizeof(double));
  if (ln_det==NULL){
    printf("Log of Determinant (ln_det) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *ln_det=0;
// determinant(R,c,c,det,ln_det);
determinant(R,det,ln_det);

printf("Determinant of R from logLikelihood_0 function = %f\n",*det);
printf("Natural Logarithm of R from logLikelihood_0 function = %f\n",*ln_det);


gsl_matrix *R_inv_I = gsl_matrix_alloc(*c, *c);
if (R_inv_I==NULL){
    printf("R-inverse minus Identity Matrix (R_inv_I) pointer within Likelihood function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
//inverse(R,c,c,I,R_inv_I);
inverse(R,c,c,I,R_inv_I,det);

double * marg_log = (double *)malloc(sizeof(double));
if (marg_log==NULL){
    printf("Logarithm of Marginal Distribution (marg_log) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
ln_Marginal(arr,r,c,alpha,beta,marg_log);
printf("Logarithm of Marginal distribution = %f\n",*marg_log);


double * gauss_k_res = (double *)malloc(sizeof(double));
if (gauss_k_res==NULL){
    printf("Gaussian Kernel Result (gauss_k_res) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
 gauss_kernel(res,r,c, R_inv_I,gauss_k_res);
printf("Sum total of Gaussian Kernel = %f\n",*gauss_k_res);


double lhood;
 lhood = ((-1)*(*r/2.0)*(*ln_det)) - (1.0/2.0)*(*gauss_k_res) + (*marg_log);

printf("Log-Likelihood value from logLikelihood_0 function = %f\n",lhood);

free(gauss_k_res);
  gauss_k_res=NULL;
  free(marg_log);
  marg_log=NULL;
  free(det);
  det=NULL;
  free(ln_det);
  ln_det=NULL;
  gsl_matrix_free(R_inv_I);
  R_inv_I=NULL;
for (int i = 0; i < (*r); i++) {
      free(res[i]);
      res[i]=NULL;
    }
    free(res);
    res=NULL;
    free(rho);
    rho=NULL;
    free(beta);
    beta=NULL;
    free(alpha);
    alpha=NULL;
for (int i = 0; i < (*c); i++) {
      free(I[i]);
      I[i]=NULL;
    }
    free(I);
    I=NULL;
    for (int i = 0; i < (*c); i++) {
      free(R[i]);
      R[i] = NULL;
    }
    free(R);
    R=NULL;
	r = NULL;c = NULL;arr=NULL;npar=NULL;
 return ((-1)*lhood);
}






double logLikelihood_1(int *npar, double *par, double **arr, int *r, int *c){


for (int i = 0;i<(*npar);i++){
if (i<6 && par[i]<1){
return INFINITY;
}
else if (i>=6 && (par[i]<=-0.9 || par[i]>=0.9)){
return INFINITY;
}
} 


double **R = (double **)malloc((*c) * sizeof(double *));
    if (R==NULL){
      printf("Coorelation Matrix R pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      R[i] = (double *)malloc((*c) * sizeof(double));
      if (R[i]==NULL){
        printf("Correlation Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

double *alpha = (double *)malloc(sizeof(double)*(*c));
    if (alpha==NULL){
      printf("Alpha Parameter vector (alpha) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    double *beta = (double *)malloc(sizeof(double)*(*c));
    if (beta==NULL){
      printf("Beta Parameter vector (beta) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    double *rho = (double *)malloc(sizeof(double)*(*c));
    if (rho==NULL){
      printf("Rho Parameter vector (rho) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }

double **res = (double **)malloc((*r) * sizeof(double *));
    if (res==NULL){
      printf("Result Matrix (res) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*r); i++) {
      res[i] = (double *)malloc((*c) * sizeof(double));
      if (res[i]==NULL){
        printf("Result Matrix (res) Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

double **I = (double **)malloc((*c) * sizeof(double *));
    if (I==NULL){
      printf("Identity Matrix I pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      I[i] = (double *)malloc((*c) * sizeof(double));
      if (I[i]==NULL){
        printf("Identity Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

for (int i = 0;i<(*npar);i++){
    if (i<3){
      alpha[i] = par[i];
    } else if (i<6){
      beta[i-3] = par[i];
    } else {
      rho[i-6] = par[i];
    }
  }

kumaraCdfMatrix(arr, r,c,res, alpha, 3, beta,3);
norm_Inv_Matrix(r, c,res);
 gen_Diag_Mat(R,c,c,1);
R[0][1] = R[1][0] = rho[0];
R[0][2] = R[2][0] = rho[1];
R[1][2] = R[2][1] = rho[2];
gen_Diag_Mat(I,c,c,1);
double *det = (double *)malloc(sizeof(double));
  if (det==NULL){
    printf("Determinant (det) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *det=0;
  double *ln_det = (double *)malloc(sizeof(double));
  if (ln_det==NULL){
    printf("Log of Determinant (ln_det) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *ln_det=0;
// determinant(R,c,c,det,ln_det);
determinant(R,det,ln_det);

printf("Determinant of R from logLikelihood_1 function = %f\n",*det);
printf("Natural Logarithm of R from logLikelihood_1 function = %f\n",*ln_det);


gsl_matrix *R_inv_I = gsl_matrix_alloc(*c, *c);
if (R_inv_I==NULL){
    printf("R-inverse minus Identity Matrix (R_inv_I) pointer within Likelihood function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
//inverse(R,c,c,I,R_inv_I);
inverse(R,c,c,I,R_inv_I,det);

double * marg_log = (double *)malloc(sizeof(double));
if (marg_log==NULL){
    printf("Logarithm of Marginal Distribution (marg_log) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
ln_Marginal(arr,r,c,alpha,beta,marg_log);
printf("Logarithm of Marginal distribution = %f\n",*marg_log);


double * gauss_k_res = (double *)malloc(sizeof(double));
if (gauss_k_res==NULL){
    printf("Gaussian Kernel Result (gauss_k_res) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
 gauss_kernel(res,r,c, R_inv_I,gauss_k_res);
printf("Sum total of Gaussian Kernel = %f\n",*gauss_k_res);


double lhood;
 lhood = ((-1)*(*r/2.0)*(*ln_det)) - (1.0/2.0)*(*gauss_k_res) + (*marg_log);

printf("Log-Likelihood value from logLikelihood_1 function = %f\n",lhood);

free(gauss_k_res);
  gauss_k_res=NULL;
  free(marg_log);
  marg_log=NULL;
  free(det);
  det=NULL;
  free(ln_det);
  ln_det=NULL;
  gsl_matrix_free(R_inv_I);
  R_inv_I=NULL;
for (int i = 0; i < (*r); i++) {
      free(res[i]);
      res[i]=NULL;
    }
    free(res);
    res=NULL;
    free(rho);
    rho=NULL;
    free(beta);
    beta=NULL;
    free(alpha);
    alpha=NULL;
for (int i = 0; i < (*c); i++) {
      free(I[i]);
      I[i]=NULL;
    }
    free(I);
    I=NULL;
    for (int i = 0; i < (*c); i++) {
      free(R[i]);
      R[i] = NULL;
    }
    free(R);
    R=NULL;
 return ((-1)*lhood);
}


double logLikelihood(double *par,int *npar, double **arr, int *r, int *c,double **res,double *alpha, double *beta, double *rho, double **R, double **I){
  
  for (int i = 0;i<(*npar);i++){
    if (i<3){
      alpha[i] = par[i];
    } else if (i<6){
      beta[i-3] = par[i];
    } else {
      rho[i-6] = par[i];
    }
  }
  int *rw1 = (int *)malloc(sizeof(int));
  if (rw1==NULL){
    printf("Number of Rows (rw1) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *rw1 = 3;
  printf("alpha vector\n");
  printVector(alpha,rw1);
  printf("Beta vector\n");
  printVector(beta,rw1);
  printf("Rho vector\n");
  printVector(rho,rw1);
  
  kumaraCdfMatrix(arr, r,c,res, alpha, 3, beta,3);
  *rw1 = 6;
  printf("Kumarswamy CDF Matrix of the first %d rows\n",*rw1);
  printMatrix(res, r, rw1, c, 0);
  printf("Kumarswamy CDF Matrix of the Last %d rows\n",*rw1);
  printMatrix(res, r, rw1, c, 1);
  
  norm_Inv_Matrix(r, c,res);
  printf("Normal CDF Inverse Matrix of the first %d rows\n",*rw1);
  printMatrix(res, r, rw1, c, 0);
  printf("Normal CDF Inverse Matrix of the Last %d rows\n",*rw1);
  printMatrix(res, r, rw1, c, 1);
  
  gen_Diag_Mat(R,c,c,1);
  R[0][1] = R[1][0] = rho[0];
  R[0][2] = R[2][0] = rho[1];
  R[1][2] = R[2][1] = rho[2];
  
  printf("Correlation Matrix\n");
  printMatrix(R, c, c, c, 0);
  printf("Identity Matrix\n");
  printMatrix(I, c, c, c, 0);
  
  double *det = (double *)malloc(sizeof(double));
  if (det==NULL){
    printf("Determinant (det) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *det=0;  
  double *ln_det = (double *)malloc(sizeof(double));
  if (ln_det==NULL){
    printf("Log of Determinant (ln_det) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *ln_det=0;  
  //determinant(R,c,c,det,ln_det);
 determinant(R,det,ln_det);  

  printf("Determinant = %f, log-determinant = %.9f, and log[det] = %f\n",*det,*ln_det,log(fabs(*det)));
  
  
  //compute Inverse of R and compute Compute R^-1 - I
  
  gsl_matrix *R_inv_I = gsl_matrix_alloc(*c, *c);
  if (R_inv_I==NULL){
    printf("R-inverse minus Identity Matrix (R_inv_I) pointer within Likelihood function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  inverse(R,c,c,I,R_inv_I,det);
  

  // Compute Marginal Distribution Logarithm.
  
  double * marg_log = (double *)malloc(sizeof(double));
  if (marg_log==NULL){
    printf("Logarithm of Marginal Distribution (marg_log) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  ln_Marginal(arr,r,c,alpha,beta,marg_log);
  printf("Log Marginal value = %f\n",*marg_log);
    
  // Compute x^t.(R^-1 - I).x
  
  double * gauss_k_res = (double *)malloc(sizeof(double));
  if (gauss_k_res==NULL){
    printf("Gaussian Kernel Result (gauss_k_res) pointer within Likelihood function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  gauss_kernel(res,r,c, R_inv_I,gauss_k_res);
  printf("Gauss Kernel Value = %f\n",*gauss_k_res);    
  
  // Compute log-likelihood
  
  double lhood;
  
  lhood = ((-1)*(*r/2.0)*(*ln_det)) - (1.0/2.0)*(*gauss_k_res) + (*marg_log);
  
printf("Log-Likelihood value from logLikelihood function = %f\n",lhood);
  
  // Free Memory.
  free(gauss_k_res);
  gauss_k_res=NULL;
  free(marg_log);
  marg_log=NULL;
  free(det);
  det=NULL;
  free(ln_det);
  ln_det=NULL;
  free(rw1);
  rw1=NULL;
  gsl_matrix_free(R_inv_I);
  R_inv_I=NULL;
  return ((-1)*lhood);
}


void kumaraCdfMatrix_gsl(gsl_matrix *arr, int *r, int *c, gsl_matrix *res, double *par){
  
  for (int i = 0;i<(*r);i++){
    for (int j = 0;j<(*c);j++){
      gsl_matrix_set(res, i, j, 1 - pow((1 - pow(gsl_matrix_get(arr,i,j),par[j])),par[3+j]));
    }
  }
  return;
}


void norm_Inv_Matrix_gsl(int *r, int *c,gsl_matrix *res){
  for (int i = 0;i<(*r);i++){
    for (int j = 0;j<(*c);j++){
      gsl_matrix_set(res,i,j, gsl_cdf_gaussian_Pinv(gsl_matrix_get(res,i,j), 1));
      //res[i][j] = gsl_cdf_ugaussian_Pinv(res[i][j]);
    }
  }
  return;
  
}

void gen_Diag_Mat_gsl(gsl_matrix *mat, int *r, int *c,int x){
  if (*r != *c){
    printf("Unequal Rows vs Columns; Matrix has to be Square Matrix.\n");
    return;
  }
  for (int i = 0;i<(*r);i++){
    for (int j = 0;j<(*c);j++){
      if (i==j){
        gsl_matrix_set(mat,i,j, x);
      } else {
        gsl_matrix_set(mat,i,j, 0);
      }  
    }
    
  }
  return;
}

void inverse_gsl(gsl_matrix *m, int *c, gsl_matrix *im){
    
  gsl_permutation *p = gsl_permutation_alloc(*c);
  if (p==NULL){
    printf("Permutation Vector (p) pointer within inverse function (using gsl_permutation) is NULL; Memory allocation error; Exit Failure\n");
    return;
  }
  
  // Calculate the Inverse.
//  gsl_linalg_LU_invert(m, p, m);
 //   gsl_linalg_LU_invx(m,p); 
gsl_linalg_cholesky_decomp1(m);                                                                                      
gsl_linalg_cholesky_invert(m);

  printf("R-inverse\n");
  gsl_matrix_fprintf(stdout,m , "%f");
  
//Calcuate difference between R^-1 and Identity
  gsl_matrix_sub(m, im);
  
  printf("R-inverse - Identity Matrix\n");
  gsl_matrix_fprintf(stdout, m, "%f");
  
  
  gsl_permutation_free(p);
  p=NULL;
  return;
}

void ln_Marginal_gsl(gsl_matrix *arr,int *r,int *c,double *par, double *marg_log){
  double temp = 0;
  for (int i = 0;i<(*c);i++){
    temp += log(par[i]*par[3+i]);
  }
  
  *marg_log = (*r) * temp;
  
  for (int i = 0;i<(*r);i++){
    temp = 0;
    for (int j = 0;j<(*c);j++){
      temp += (par[j]-1)*log(gsl_matrix_get(arr,i,j)) + (par[3+j]-1)*log(1-pow(gsl_matrix_get(arr,i,j),par[j]));
    }
    *marg_log += temp;
  }
  //printf("Marginal Distribution log-vaue=%f\n",*marg_log);
  return;
}


void gauss_kernel_gsl(gsl_matrix *res, int *r, int *c,gsl_matrix *R,double *gauss_res){
  *gauss_res=0;
  double temp, *tmp1 = (double *)malloc(sizeof(double)*(*c));
  if (tmp1==NULL){
    printf("Temporary pointer 1 (tmp1) within gauss_kernel_gsl function is NULL; Memory allocation error; Exit Failure\n");
    return;
  }
  for (int i = 0;i<(*r);i++){
    temp = 0;
    for (int j = 0;j<(*c);j++){
      tmp1[j] = (gsl_matrix_get(res,i,0)*gsl_matrix_get(R,0,j))+(gsl_matrix_get(res,i,1)*gsl_matrix_get(R,1,j))+(gsl_matrix_get(res,i,2)*gsl_matrix_get(R,2,j));
      temp += (tmp1[j])*(gsl_matrix_get(res,i,j));
    }
    *gauss_res += temp;
  }
  
  free(tmp1);
  tmp1=NULL;
  return;
}




void determinant_gsl(gsl_matrix *arr, int *c, double *ln_det){

gsl_permutation *p1 = gsl_permutation_alloc(*c);
  if (p1==NULL){
    printf("Permutation vector (p1) pointer within determinant_gsl function (using gsl_permutation) is NULL; Memory allocation error; Exit Failure\n");
    return;
  }
 
gsl_matrix *m = gsl_matrix_alloc(*c,*c);
Copy_Matrix_Data(NULL, arr, NULL, m, c, c);
 
  int signum1;
  
  // Perform LU decomposition
  gsl_linalg_LU_decomp(m, p1, &signum1);


// Calculate the Natural Logarithm of determinant
  // gsl_linalg_LU_det(arr, signum);
double det = gsl_linalg_LU_det(m, signum1);
//printf("Determinant of R in determinant_gsl function = %f\n",gsl_linalg_LU_det(m, signum1));  
printf("Determinant of R in determinant_gsl function = %f\n",det);

*ln_det = gsl_linalg_LU_lndet(m);
  
  gsl_permutation_free(p1);
  p1=NULL;
  //gsl_matrix_free(m1);
  gsl_matrix_free(m);
  m=NULL;
return;
}


double logLhood_gsl(double *par, gsl_matrix *arr, int *r, int *c,gsl_matrix *res, gsl_matrix *R, gsl_matrix *I){

// Apply Kumara Ced on Original Data
kumaraCdfMatrix_gsl(arr, r,c,res, par);
printf("Kumaraswamy Matrix First 10 Rows\n");
printMatrix_gsl(res, r,10,c, 0);
 printf("Kumaraswamy Matrix Last 10 Rows\n");
printMatrix_gsl(res, r,10,c, 1);

// Apply Norm Inverse on Kumara Cdf data
norm_Inv_Matrix_gsl(r, c,res);
 printf("Norm Inverse Matrix First 10 Rows\n");
printMatrix_gsl(res, r,10,c, 0);
 printf("Norm Inverse Matrix Last 10 Rows\n");
printMatrix_gsl(res, r,10,c, 1);

// Correlation Matrix
gen_Diag_Mat_gsl(R, c, c,1);
gsl_matrix_set(R,0,1,par[6]);
gsl_matrix_set(R,1,0,par[6]);
gsl_matrix_set(R,0,2,par[7]);
gsl_matrix_set(R,2,0,par[7]);
gsl_matrix_set(R,1,2,par[8]);
gsl_matrix_set(R,2,1,par[8]);
printf("Correlation Matrix R\n");
printMatrix_gsl(R, c,3,c, 0);

double *ln_det1 = (double *)malloc(sizeof(double));
  if (ln_det1==NULL){
    printf("Log of Determinant (ln_det1) pointer within logLhood_gsl function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
// Compute Logarithm of Determinant of R
//*ln_det1 = gsl_linalg_LU_lndet(R);
determinant_gsl(R,c,ln_det1);
printf("Log Determinant of R =  %f\n",*ln_det1);

printMatrix_gsl(R, c,3,c, 0);

//compute Inverse of R and compute R^-1 - I
inverse_gsl(R,c,I);
printf("R^(-1) - I\n");
printMatrix_gsl(R, c,3,c, 0);

// Compute Marginal Distribution Logarithm.
  
  double *marg_log1 = (double *)malloc(sizeof(double));
  if (marg_log1==NULL){
    printf("Logarithm of Marginal Distribution (marg_log1) pointer within logLhood_gsl function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  ln_Marginal_gsl(arr,r,c,par,marg_log1);
printf("Marginal Loglikelihood Result from  logLhood_gsl function = %f\n",*marg_log1);

// Compute x^t.(R^-1 - I).x (Gaussian Kernel)
  
  double *gauss_k_res1 = (double *)malloc(sizeof(double));
  if (gauss_k_res1==NULL){
    printf("Gaussian Kernel Result (gauss_k_res1) pointer within logLhood_gsl function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  gauss_kernel_gsl(res,r,c, R,gauss_k_res1);
  printf("Sum total of Gauss Kernel Result from  logLhood_gsl function = %f\n",*gauss_k_res1);


// Compute loglikelihood value.

double logLhood;

logLhood = (((-1)*(*r/2.0)*(*ln_det1)) - (1.0/2.0)*(*gauss_k_res1) + (*marg_log1));

// free memory
free(gauss_k_res1);
gauss_k_res1 = NULL;
free(ln_det1);
  ln_det1=NULL;
free(marg_log1);
  marg_log1=NULL;

printf("Log-likelihood value from loglikelihood_gsl function = %f\n",logLhood);

// return Negative of Log-Likelihood
return (-1)*(logLhood);
}

void printVector_gsl(gsl_vector *arr,int *size){
  for (int i = 0;i<(*size);i++){
    printf("%f ",gsl_vector_get(arr,i));
  }
  printf("\n");
  return;
}

void printMatrix_gsl(gsl_matrix *arr, int *nrow,int r, int *c, int tail){
  if (!tail){
  for (int i = 0;i<(r);i++){
    for (int j = 0;j<(*c);j++){
      printf("%f ",gsl_matrix_get(arr,i,j));
    }
    printf("\n");
  }
  }
  else {
    for (int i = (*nrow-1)-(r)+1;i<(*nrow);i++){
      for (int j = 0;j<(*c);j++){
        printf("%f ",gsl_matrix_get(arr,i,j));
      }
      printf("\n");
    }
  }
  return;
}



void printVector(double *arr,int *size){
  for (int i = 0;i<(*size);i++){
    printf("%f ",arr[i]);
  }
  printf("\n");
  return;
}

void printMatrix(double **arr, int *nrow,int *r, int *c, int tail){
  if (!tail){
  for (int i = 0;i<(*r);i++){
    for (int j = 0;j<(*c);j++){
      printf("%f ",arr[i][j]);
    }
    printf("\n");
  }
  }
  else {
    for (int i = (*nrow-1)-(*r)+1;i<(*nrow);i++){
      for (int j = 0;j<(*c);j++){
        printf("%f ",arr[i][j]);
      }
      printf("\n");
    }
  }
  return;
}


void createMatrix(const char *file_path,double **arr){
  FILE *fp1;
  fp1 = fopen(file_path,"r");
  if (fp1==NULL) {
    fprintf(stderr, "Error opening .txt file: %s\n", file_path);
    return;
  }
  
  char line[MAX_LINE_LENGTH];
  int line_count = 0;
  int b = 0;
  double d1,d2,d3;
  while (fgets(line, sizeof(line), fp1)) {
    
    b = sscanf(line, "%lf,%lf,%lf", &d1,&d2,&d3);
    if (b>0){
      arr[line_count][0] = d1;
      arr[line_count][1] = d2;
      arr[line_count][2] = d3;
      
      //printf("%d\n",b);
      line_count++;
    }
  }
  
  
  
  fclose(fp1);
  
  return;
}

void checkDim(const char *file_path, int *r, int *c){
  
  FILE *fp1;
  fp1 = fopen(file_path,"r");
  if (fp1==NULL) {
    fprintf(stderr, "Error opening .txt file: %s\n", file_path);
    return;
  }
  
  char line[MAX_LINE_LENGTH];
  int line_count = 0;
  int b = 0;
  double d1,d2,d3;
  while (fgets(line, sizeof(line), fp1)) {
    
    b = sscanf(line, "%lf,%lf,%lf", &d1,&d2,&d3);
    if (b>0){
      *c = b;
      //printf("%d\n",b);
      line_count++;
    }
  }
  
  *r = line_count;
  
  fclose(fp1);
  
  
  
  return;
  }

void Copy_Matrix_Data(double **source, gsl_matrix *src, double **dest, gsl_matrix *destMat, int *r, int *c){
    
if ((source==NULL && src==NULL) || (dest==NULL && destMat==NULL)){
printf("Both Source and Destination Matrices cannot be Empty or NULL Matrices. Wrong Input. Exit Failure\n");
return;
}

if (source!=NULL){

if (dest !=NULL){
for (int i = 0;i<(*r);i++){
for (int j = 0; j<(*c);j++){
dest[i][j] = source[i][j];
}
}
}

if (destMat!=NULL){
for (int i = 0;i<(*r);i++){
for (int j = 0; j<(*c);j++){
gsl_matrix_set(destMat,i,j,source[i][j]);

}
}

}

}

if (src!=NULL){

if (dest !=NULL){
 for (int i = 0;i<(*r);i++){
 for (int j = 0; j<(*c);j++){
 dest[i][j] = gsl_matrix_get(src,i,j);
}
}
}
if (destMat!=NULL){
for (int i = 0;i<(*r);i++){
for (int j = 0; j<(*c);j++){
gsl_matrix_set(destMat,i,j,gsl_matrix_get(src,i,j));
}
}
}


}


return;
}

//void copyVector(double *src, int *num_src, double *dest, int *num_dest, int forward)
void copyVector(double *src, int *num_src, int start_src, double *dest, int *num_dest, int start_dest){

if (*num_src<=*num_dest){
for (int i = start_src;i<(*num_src);i++){
dest[start_dest]=src[i];
start_dest++;
}
}
else{
for (int i = start_dest;i<(*num_dest);i++){
dest[i]=src[start_src];
start_src++;
}
}

/*
// forward = 0;
else {
if (*num_src<=*num_dest){
for (int i = 0;i<(*num_src);i++){
dest[i]=src[i];
}
}
 else{
for (int i = 0;i<(*num_dest);i++){
dest[i]=src[(*num_src-(*num_dest))+i];

}
}
}
*/
return;
}
  
  // *** End of Function Definitions *****
  
 
  
  
  
  // *** Main Function ********

  int main(void){
    clock_t begin = clock();
	
    //const char *txt_file_path = "/home/user123/STAT6800_F24_Codes/Project/MLE_snedecorMural_RGBdata.2_v6.txt";
	//const char *txt_file_path = "/home/user123/STAT6800_F24_Codes/Project/data_sim_RGB_R.txt";
    //const char *txt_file_path = "/home/user123/STAT6800_F24_Codes/Project/data_sim_RGB_R_v1.txt";
	const char *txt_file_path = "/home/user123/STAT6800_F24_Codes/Project/data_sim_RGB_R_v2.txt";
	// const char *txt_file_path = "/home/user123/STAT6800_F24_Codes/Project/data_sim_RGB_R_v3.txt";
	//FILE *fp1; 
    // *fp2;
    //fp1 = read(txt_file_path,"r");
    //fp2 = read("","r");
    
    int *row = malloc(sizeof *row), *col = malloc(sizeof *col);
    if (row==NULL || col==NULL){
      printf("Either row or col pointer NULL or both; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    *row = 0; *col = 0;
    printf("Source of Data txt file\n");
    printf("%s\n",txt_file_path);
    printf("Rows = %d ; Columns = %d\n",*row,*col);
    
    checkDim(txt_file_path,row,col);
    printf("Fetched Dimensions from the Data txt file\n");
    
    //printf("%s\n",txt_file_path);
    printf("Rows = %d ; Columns = %d\n",*row,*col);
    
    double **matrix = (double **)malloc((*row) * sizeof(double *));
    if (matrix==NULL){
      printf("Data Matrix pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*row); i++) {
      matrix[i] = (double *)malloc((*col) * sizeof(double));
      if (matrix[i]==NULL){
        printf("Data Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }
    createMatrix(txt_file_path,matrix);
    
    //printMatrix(matrix,row,col);
    printf("\n");
    int *rw = malloc(sizeof(int));
    if (rw==NULL){
      printf("Number of Rows (rw) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    *rw = 6;
    printf("Head of Data Matrix, showing first %d rows\n",*rw);
    printMatrix(matrix,row,rw,col,0);
    printf("Tail of Data Matrix, showing Last %d rows\n",*rw);
    printMatrix(matrix,row,rw,col,1);
    
   // printf("Rows = %d ; Columns = %d\n",*row,*col);
   
   // *************************************** 
  // Parameter Declaration and Initialization.

    double *mu = (double *)malloc(sizeof(double)*(*col));
    if (mu==NULL){
      printf("Mean Vector (mu) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    //printf("Mean \"mu\" vector\n");
    //printVector(mu,col);
    
    double **Rmat = (double **)malloc((*col) * sizeof(double *));
    if (Rmat==NULL){
      printf("Coorelation Matrix Rmat pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*col); i++) {
      Rmat[i] = (double *)malloc((*col) * sizeof(double));
      if (Rmat[i]==NULL){
        printf("Correlation Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }
    //gen_Diag_Mat(Rmat,col,col,1);
    //printf("Correlation Matrix\n");
     // printMatrix(Rmat,col,col,col,0);
    
    double **Imat = (double **)malloc((*col) * sizeof(double *));
    if (Imat==NULL){
      printf("Identity Matrix Imat pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*col); i++) {
      Imat[i] = (double *)malloc((*col) * sizeof(double));
      if (Imat[i]==NULL){
        printf("Identity Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }
    gen_Diag_Mat(Imat,col,col,1);
    printf("Identity Matrix\n");
    printMatrix(Imat,col,col,col,0);
    
    
      //int *npar = &(int){9};
      int *npar = malloc(sizeof(int));
      if (npar==NULL){
        printf("Number of Parameters (npar) pointer NULL; Memory allocation error; Exit Failure\n");
        return EXIT_FAILURE;
      }
    *npar = 9;
    double *par = (double *)malloc((*npar)*sizeof(double));
    if (par==NULL){
      printf("Parameter Vector (par) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
	
	// For Simulation Purposes, Following is the True Parameter Vector for a Single Component
	//double true_par[] = {1.01,1.02,1.03,1.10,1.11,1.12,0.01,0.02,0.03}; // For data_sim_RGB_R
	//double true_par[] = {1.111000, 1.224000, 1.339000, 1.540000, 1.862120, 1.971200, 0.028400, 0.036000, 0.057000}; // For data_sim_RGB_R_v1 and data_sim_RGB_R_v2
double true_par[] = {1.850139, 2.711652, 1.733174, 2.939113, 5.928671, 3.268104, 0.640667, -0.471451, 0.002754}; 
// For data_sim_RGB_R_v3
	
//double par1[] = {0.1,0.1,0.1,0.2,0.2,0.2,0.01,0.01,0.01};
//    double par1[] = {0.1,0.1,0.1,0.2,0.2,0.2,-0.01,-0.01,-0.1};
  //  double par1[] = {0.184810,0.397046,0.426236,0.874712,0.708043,0.553045,-0.193505, -0.967325,0.233445};
   // double par1[] = {0.184810,0.397046,0.426236,0.874712,0.708043,0.553045,-0.967325,0.233445,  -0.193505};
//double par1[] = {1.01,1.02,1.03,1.10,1.11,1.12,0.01,0.02,0.03};
//double par1[] = {1.622059, 1.499512, 1.245148, 1.676587, 1.740299, 1.915216, -0.253945, 0.497508, -0.241771};
//double par1[] = {1.256887, 1.834541, 1.297201, 1.951179, 1.446405, 1.812305, 0.386707, 0.385220, 0.387552};
//double par1[] = {1.291469, 1.070465, 1.472910, 1.401473, 1.730309, 1.226286, -0.770841, -0.403360, 0.802146};


srand(time(NULL));
//double par1[] = {1.344078, 4.217246, 3.981841, 4.019280, 1.013308, 2.676602, -0.178829, -0.463075, 0.446520};
   for (int i = 0;i<(*npar);i++){
     // par[i] = par1[i];
	 if (i<6){
par[i] = 1.0 + (rand()/(RAND_MAX/(2.0 - (1.0))));
} else {
par[i] = -0.9 + (rand()/(RAND_MAX/(0.9 - (-0.9))));
}
    }
    printf("Parameter Vector\n");
    printVector(par,npar);
    
    double *alpha = (double *)malloc(sizeof(double)*3);
    if (alpha==NULL){
      printf("Alpha Parameter vector (alpha) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    double *beta = (double *)malloc(sizeof(double)*3);
    if (beta==NULL){
      printf("Beta Parameter vector (beta) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    double *rho = (double *)malloc(sizeof(double)*3);
    if (rho==NULL){
      printf("Rho Parameter vector (rho) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    
    
  // *****************************************
  
    // **** Computation of Log-Likelihood ****
   
printf("**** Computation of Log-Likelihood ****\n");
 
    double **result_mat = (double **)malloc((*row) * sizeof(double *));
    if (result_mat==NULL){
      printf("Result Matrix (result_mat) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*row); i++) {
      result_mat[i] = (double *)malloc((*col) * sizeof(double));
      if (result_mat[i]==NULL){
        printf("Result Matrix (result_mat) Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }
    
    printf("Log-likelihood = %f\n",logLikelihood(par,npar, matrix, row, col,result_mat,alpha, beta,rho,Rmat, Imat));
    
  printf("**** End of Computation of Log-Likelihood ****\n");  
    // **********************
    
    // *********** Computation of Log-Likelihood using gsl-library *****************

printf("**** Computation of Log-Likelihood using gsl-library ****\n");
        double lhood_res;
        gsl_matrix *mat = gsl_matrix_alloc(*row, *col), *res =  gsl_matrix_alloc(*row, *col), *R =  gsl_matrix_alloc(*col, *col), *I =  gsl_matrix_alloc(*col, *col);
        gen_Diag_Mat_gsl(I, col, col,1);    
 Copy_Matrix_Data(matrix, NULL, NULL, mat, row, col);
 //gsl_matrix_fprintf(stdout,mat,"%f");

printf("Original Data First 10 Rows under gsl-library\n");               
printMatrix_gsl(mat, row,10,col, 0);
printf("Original Data Last 10 Rows under gsl-library\n");
printMatrix_gsl(mat, row,10,col, 1);

        lhood_res = logLhood_gsl(par, mat, row, col, res, R, I);

    printf("Log-Likelihood result using gsl-library = %f\n",lhood_res);

printf("**** End of Computation of Log-Likelihood using gsl-library ****\n");

// **********************************************

// ********* Log-likelihood using Log-likelihood_1 function ******************

printf(" ********* Log-likelihood using Log-likelihood_1 function ******************\n");

printf("Log-Likelihood obtained using log-likelihood1 function = %f\n",logLikelihood_1(npar,par, matrix, row, col));


printf(" End of ********* Log-likelihood using Log-likelihood_1 function ******************\n");

    // ******************************************

//sleep(8);

    // ************** Maximization of log-Likelihood *********

// Cited from the C-version of "Nelder-Mead Algorithm" in testmin.c file


    const double abstol = 1e-20;
	const double reltol = 1e-20;
	const double alp  = 1.0; // default  reflection factor * /
	const double bet   = 0.5; // default contraction factor * /
	const double gamma  = 2.0; // default expansion factor * /
	const int    trc    = 0;   // trace off * /    

    int fail, fncnt, maxit=10000;
	double fmin;
	
    double *final = (double *)malloc((*npar)*sizeof(double));    
    if (final==NULL){
printf("Parameter Vector (final) pointer NULL; Memory allocation error; Exit Failure\n");
return EXIT_FAILURE;
}    

double *par_init = (double *)malloc((*npar)*sizeof(double));  
if (par_init==NULL){    
printf("Original Initial Parameter Vector (par_init) pointer NULL; Memory allocation error; Exit Failure\n");       
return EXIT_FAILURE; 
}

copyVector(par, npar, 0,par_init, npar, 0);
printf("Initial Parameter Vector par\n");
printVector(par,npar);
printf("New Initial Parameter Vector par_init\n");
printVector(par_init,npar);



//sleep(8);
    
// Simultaneous Maximization of Both Marginal and Gaussian Copula parameters.
nelder_mead_min_v1(npar, par, final, &fmin, logLikelihood_1, &fail, abstol, reltol, matrix, 
			alp, bet, gamma, trc, &fncnt, maxit,row,col);
	

	
	for (int i = 0; i < (*npar); i++) printf("sol[%d] = %f ",i, final[i]);

	printf("min value = %f\n", fmin);
 
//printVector(par,npar);
printf("Final Estimates of Parameters after Optimization\n");
printVector(final,npar);

printf("Log-Likelihood of Final Parameter estimates obtained using log-likelihood1 function = %f\n",logLikelihood_1(npar,final, matrix, row, col));
 
 
 // Cited from the C-version of "Nelder-Mead Algorithm" in testmin.c file
 RealData *Y_dat;
Y_dat = malloc(sizeof(RealData));
	
Y_dat->n = *row;
Y_dat->col = *col;
Y_dat->x = matrix;
Y_dat->np = NULL;
Y_dat->par = NULL;
 
 double *final_1 = (double *)malloc((*npar)*sizeof(double));    
    if (final_1==NULL){
printf("Parameter Vector (final_1) pointer NULL; Memory allocation error; Exit Failure\n");
return EXIT_FAILURE;
}    
 
 copyVector(par_init,npar, 0,par,npar,0);
printf("Resetting Values of par vector\n");
printVector(par,npar);
 
 nelder_mead_min(*npar, par, final_1, &fmin, logLikelihood_0, &fail, abstol, reltol, Y_dat, alp, bet, gamma, trc, &fncnt, maxit);
 
 for (int i = 0; i < (*npar); i++) printf("sol[%d] = %f ",i, final_1[i]);
	printf("min value = %f\n", fmin);
 

printf("Final Estimates of Parameters after Optimization using Orginal Nelder_Mead function\n");
printVector(final_1,npar);

printf("Log-Likelihood of Final Parameter estimates obtained through Original Nelder_Mead function using log-likelihood_0 function = %f\n",logLikelihood_0(*npar,final_1, Y_dat));
 
//sleep(8);

//void copyVector(double *src, int *num_src, double *dest, int *num_dest);

// Cited from Kosmidis and Karlis (2016) paper "Model-based clustering using copulas with applications"
// For getting MLEs on each partitions of data obtained from k-means algorithm, following are the 2-steps of Maximization using Nelder-Mead optimizer.

int n_marginal = N_MARGINAL, n_copula = N_COPULA, *n_marg = &n_marginal, *n_cop = &n_copula;

double *par_marginal = (double *)malloc((*npar-(*n_cop))*sizeof(double));
if (par_marginal==NULL){     
printf("Original Initial Marginal Parameter Vector (par_marginal) pointer NULL; Memory allocation error; Exit Failure\n");
return EXIT_FAILURE;   
}

//void copyVector(double *src, int *num_src, int start_src, double *dest, int *num_dest, int start_dest)

copyVector(par_init, npar, 0, par_marginal, n_marg, 0);
printf("Initial Values of Marginal Parameters\n");
printVector(par_marginal, n_marg);

double *par_copula = (double *)malloc((*npar-(*n_marg))*sizeof(double));
if (par_copula==NULL){  
printf("Original Initial Copula Parameter Vector (par_copula) pointer NULL; Memory allocation error; Exit Failure\n");
return EXIT_FAILURE;  
} 

copyVector(par_init, npar, *npar-(*n_cop),par_copula, n_cop, 0);
printf("Initial Values of Copula Parameters\n");
printVector(par_copula, n_cop);

copyVector(par_init,npar, 0,par,npar,0);
printf("Resetting Values of par vector\n");
printVector(par,npar);

double *final_marg = (double *)malloc((*n_marg)*sizeof(double));
if (final_marg==NULL){
    printf("Final Marginal Parameter Vector (final_marg) pointer is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }

double *final_copula = (double *)malloc((*n_cop)*sizeof(double));
if (final_copula==NULL){
    printf("Final Copula Parameter Vector (final_copula) pointer is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }

//sleep(8);

// Maximization Step-1 for Marginal Parameters:

//fmin=0.0;

nelder_mead_min_v3(n_marg, par_marginal, final_marg, &fmin, logLikelihood_marg, &fail, abstol, reltol, matrix,alp, bet, gamma, trc, &fncnt, maxit,row,col,npar,par);

for (int i = 0; i < (*n_marg); i++) printf("sol[%d] = %f ",i, final_marg[i]);
 printf("min value = %f\n", fmin);
printf("Initial Values of par vector\n");
 printVector(par,npar);
copyVector(final_marg,n_marg, 0,par,npar,0);
printf("Final Values of par vector after Maximization of Marginal Parameters Step-1\n");
printVector(par,npar);

// Maximization Step-2: for Copula Parameters:

//sleep(8);

//fmin=0.0;


 nelder_mead_min_v3(n_cop, par_copula, final_copula, &fmin, logLikelihood_cop, &fail, abstol, reltol, matrix,alp, bet, gamma, trc, &fncnt, maxit,row,col,npar,par);

for (int i = 0; i < (*n_cop); i++) printf("sol[%d] = %f ",i, final_copula[i]);   
printf("min value = %f\n", fmin);    
printf("Prior Values of par vector\n");     
printVector(par,npar);  
copyVector(final_copula,n_cop, 0,par,npar,*npar - *n_cop);   
printf("Final Values of par vector after Maximization of Copula Parameters Step-2\n");    
printVector(par,npar);

//sleep(5);

//*** Conditional Maximization using the original Nelder-Mead function in (nelder-mead-min_v0.c file)

copyVector(par_init, npar, 0, par_marginal, n_marg, 0);
printf("Initial Values of Marginal Parameters\n");
printVector(par_marginal, n_marg);

copyVector(par_init, npar, *npar-(*n_cop),par_copula, n_cop, 0);
printf("Initial Values of Copula Parameters\n");
printVector(par_copula, n_cop);

copyVector(par_init,npar, 0,par,npar,0);
printf("Resetting Values of par vector\n");
printVector(par,npar);

double *final_marg_1 = (double *)malloc((*n_marg)*sizeof(double));
if (final_marg_1==NULL){
    printf("Final Marginal Parameter Vector (final_marg_1) pointer is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }

double *final_copula_1 = (double *)malloc((*n_cop)*sizeof(double));
if (final_copula_1==NULL){
    printf("Final Copula Parameter Vector (final_copula_1) pointer is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }

Y_dat->n = *row;
Y_dat->col = *col;
Y_dat->x = matrix;
Y_dat->np = npar;
Y_dat->par = par;

// Maximization Step-1 for Marginal Parameters using Orginal Nelder-Mead function:

/*
for (int i = 0;i<(*n_marg);i++){
	//if (i<3){
		if (i<(*n_marg/2)){
		par_marginal[i] = exp(par_marginal[i]);
		//par_marginal[i] = 1+exp(par_marginal[i]);
	}
	else {
		par_marginal[i] = 1+exp(par_marginal[i]);
		//par_marginal[i] = exp(par_marginal[i]);
	}
}
*/


nelder_mead_min(*n_marg, par_marginal, final_marg_1, &fmin, logLikelihood_marg_0, &fail, abstol, reltol, matrix,alp, bet, gamma, trc, &fncnt, maxit);

/*
 for (int i = 0;i<(*n_marg);i++){
	if (i<(*n_marg/2)){
		final_marg[i] = log(final_marg[i]);
		//final_marg[i] = log(final_marg[i]-1);
	}
	else {
		final_marg[i] = log(final_marg[i]-1);
		//final_marg[i] = log(final_marg[i]);
	}
}
*/ 


for (int i = 0; i < (*n_marg); i++) printf("sol[%d] = %f ",i, final_marg_1[i]);
 printf("min value = %f\n", fmin);
printf("Initial Values of par vector\n");
 printVector(par,npar);
copyVector(final_marg_1,n_marg, 0,par,npar,0);
printf("Final Values of par vector after Maximization of Marginal Parameters using Original Nelder-Mead function Step-1\n");
printVector(par,npar);

Y_dat->par = par;

// Maximization Step-2: for Copula Parameters using Original Nelder-Mead function:

/*
for (int i = 0;i<(*n_cop);i++){
	par_copula[i] = tanh(par_copula[i]);
	}
*/


nelder_mead_min(*n_cop, par_copula, final_copula_1, &fmin, logLikelihood_cop_0, &fail, abstol, reltol, Y_dat,alp, bet, gamma, trc, &fncnt, maxit);

/*
for (int i = 0;i<(*n_cop);i++){
	final_copula[i] = atanh(final_copula[i]);
	}
  */

for (int i = 0; i < (*n_cop); i++) printf("sol[%d] = %f ",i, final_copula_1[i]);   
printf("min value = %f\n", fmin);    
printf("Prior Values of par vector\n");     
printVector(par,npar);  
copyVector(final_copula_1,n_cop, 0,par,npar,*npar - *n_cop);   
printf("Final Values of par vector after Maximization of Copula Parameters using Original Nelder-Mead function Step-2\n");    
printVector(par,npar);




// Finally after Maximization of Marginal and Copula Parameters.

printf("**************** Final Results **************\n");

printf("\nTrue Population parameters that were used to Simulate Data\n");
printVector(true_par,npar);
printf("\nInitial Parameter Vector before MLE estimation\n");
printVector(par_init,npar);
printf("\nFinal Parameter Vector after Simultaneous MLE estimation\n");
printVector(final,npar);
printf("\nFinal Parameter Vector after 2-steps Conditional Maximization MLE estimation\n");
printVector(par,npar);

printf("Simultaneous Log-Likelihood of Final Parameter estimates obtained using log-likelihood_1 function = %f\n",logLikelihood_1(npar,final, matrix, row, col));

printf(" Log-Likelihood of Two-Step Estimation of Final Parameter estimates obtained using log-likelihood_1 function = %f\n",logLikelihood_1(npar,par, matrix, row, col));


printf("\n Final Estimates of Parameters after Optimization using Orginal Nelder_Mead function\n");
printVector(final_1,npar);

printf("\n Simultaneous Log-Likelihood of Final Parameter estimates obtained through Original Nelder_Mead function using log-likelihood_0 function = %f\n",logLikelihood_0(*npar,final_1, Y_dat));
 
printf("\n Final Estimates of Parameters after 2-step Conditional Maximization using Orginal Nelder_Mead function\n");
printVector(par,npar);

printf("\n Log-Likelihood of Final Parameter estimates obtained through 2-step Conditional Maximization using Original Nelder_Mead function using log-likelihood_0 function = %f\n",logLikelihood_0(*npar,par, Y_dat));


    // ******************************
    
    // Free Up Memory
   // free(fmin);
   // fmin = NULL;
   free(final_1);
   final_1=NULL;
   free(Y_dat);
   Y_dat=NULL;
   free(final_copula_1);
    final_copula_1=NULL;
    free(final_marg_1);
     final_marg_1=NULL;
    free(final_copula);
    final_copula=NULL;
    free(final_marg);
     final_marg=NULL;
    free(par_init);
    par_init=NULL;
    free(par_copula);
    par_copula=NULL;
    free(par_marginal);
    par_marginal=NULL;
    n_marg=NULL;
    n_cop=NULL;        
    free(final);
    final=NULL;
    gsl_matrix_free(mat);
    mat = NULL;
    gsl_matrix_free(res);
    res=NULL;
    gsl_matrix_free(R);
    R=NULL;
    gsl_matrix_free(I);
    I=NULL;
    for (int i = 0; i < (*row); i++) {
      free(result_mat[i]);
      result_mat[i]=NULL;
    }
    free(result_mat);
    result_mat=NULL;
    free(rho);
    rho=NULL;
    free(beta);
    beta=NULL;
    free(alpha);
    alpha=NULL;
    //free(par1);
    free(par);
    par=NULL;
    free(npar);
    npar=NULL;
    for (int i = 0; i < (*col); i++) {
      free(Imat[i]);
      Imat[i]=NULL;
    }
    free(Imat);
    Imat=NULL;
    for (int i = 0; i < (*col); i++) {
      free(Rmat[i]);
      Rmat[i] = NULL;
    }
    free(Rmat);
    Rmat=NULL;
    free(mu);
    mu=NULL;
    free(rw);
    rw=NULL;
    for (int i = 0; i < (*row); i++) {
      free(matrix[i]);
      matrix[i] = NULL;
      }
    free(matrix);
    matrix=NULL;
    
    free(row);
    row=NULL;
    free(col);
    col=NULL;
    //fclose(fp1);
	clock_t end = clock();
	printf("\nTotal Program Execution Time = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);
    return EXIT_SUCCESS;
  }
  // **** End of Main function *****
  
  
  
