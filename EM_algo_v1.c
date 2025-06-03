
// C-code for Estimation of Parameters of Gaussian Copula-based Model using EM algorithm for "G" number of components. 

/*

To Compile: 

gcc -o EM_algo_v1 EM_algo_v1.c nelder_mead_min_v2.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3


gcc -o EM_algo_v1 EM_algo_v1.c nelder_mead_min_v2.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g  -fsanitize=address -fno-omit-frame-pointer

//gcc -o EM_algo_v1 EM_algo_v1.c data_IO.o nelder_mead_min_v2.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -O3

// For Memory Leak
gcc -o EM_algo_v1 EM_algo_v1.c data_IO.o nelder_mead_min_v2.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -O3 -fsanitize=address -fno-omit-frame-pointer



To execute: ./EM_algo_v1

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
#include"nelder_mead_min_v2.h"
#include <unistd.h>
#define MAX_LINE_LENGTH 1024
#define G 16 // Number of components
#define MAXITER 100 // Number of Maximum Iterations for the algorithm.
#define NPAM 9 // Number of Parameters
//#include "data_IO.h"

// ****************** Function Declarations ****************

//static inline double comp_density(double *x, double *par, int *d, int *np, double **R, double **I,double *res_vector, double **Rmat_res, double *det, double *kum_res, double *gauss_res);
double comp_density(double *x, double *par, int *d, int *np, double **R, double **I,double *res_vector, double **Rmat_res, double *det, double *kum_res, double *gauss_res);
//static inline void E_step(double **arr,int *r,int *c,double **par, double *pi, int g, double **pmat, int *npar,double **Rmat,double **Imat);
void E_step(double **arr,int *r,int *c,double **par, double *pi, int g, double **pmat, int *npar,double **Rmat,double **Imat);
//static inline void M_step_1(double **prob_mat, double *pi, int *r, int g);
void M_step_1(double **prob_mat, double *pi, int *r, int g);
//static inline void M_step_2(double **data, double **prob_mat, double **par, int *r, int *c, int *npar, int g);
void M_step_2(double **data, double **prob_mat, double **par, int *r, int *c, int *npar, int g);

static inline void checkDim(const char *file_path, int *r, int *c);
static inline void createMatrix(const char *file_path,double **arr);
static inline void printMatrix(double **arr, int *nrow,int r, int *c, int tail);
static inline void printVector(double *arr,int *size);
static inline void gen_Diag_Mat(double **mat, int *r, int *c,int x);
void createMatrix_file(const char* file_path, double **arr, int *r, int *c);



//static inline void kumaraCdfMatrix(double *arr, int *c, double *par,double *res);
 void kumaraCdfMatrix(double *arr, int *c, double *par,double *res);
//static inline void norm_Inv_Matrix(int *c,double *res);
 void norm_Inv_Matrix(int *c,double *res);
//static inline  void determinant(double **arr, double *det);
void determinant(double **arr, double *det);
//static inline  void inverse(double **arr,int *r, int *c, double **imat, double **res, double *det);
void inverse(double **arr,int *r, int *c, double **imat, double **res, double *det);
//static inline void kumaraCdfMatrix_1(double **arr, int *r, int *c,double **res, double *par);
void kumaraCdfMatrix_1(double **arr, int *r, int *c,double **res, double *par);
//static inline void norm_Inv_Matrix_1(int *r, int *c,double **res);
void norm_Inv_Matrix_1(int *r, int *c,double **res);
//static inline  void kumaraPDF(double *arr, int *c, double *par,double *res);
void kumaraPDF(double *arr, int *c, double *par,double *res);
//static inline void gauss_kernel(double *arr, int *r, int *c, double **R, double *res, double *result);
void gauss_kernel(double *arr, int *r, int *c, double **R, double *res, double *result);
//static inline void gauss_kernel_1(double **res, int *r, int *c, double **R_inv,double *gauss_res);
void gauss_kernel_1(double **res, int *r, int *c, double **R_inv,double *gauss_res);
//static inline void ln_Marginal_1(double **arr,int *r,int *c,double *par, double *marg_log);
void ln_Marginal_1(double **arr,int *r,int *c,double *par, double *marg_log);
//static inline double logLikelihood_1(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g);
double logLikelihood_1(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g);
//static inline double logLikelihood_2(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g);
double logLikelihood_2(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g);
static inline  double logLikelihood(double **par, double **arr, int *r, int *c, double **prob_mat, int *npar, int g, double *pi, double **R, double **I);


// ************************************************************



// ******************** Function Definitions *****************


void createMatrix_file(const char* file_path, double **arr, int *r, int *c){

  FILE *fp1;
  fp1 = fopen(file_path,"r");
  if (fp1==NULL) {
    fprintf(stderr, "Error opening file: %s\n", file_path);
    return;
  }
  
  char line[MAX_LINE_LENGTH];
  int line_count = 0,count,b=0;
//  int b = 0,count;
  double d1;
    char *token = NULL;
  while (fgets(line, sizeof(line), fp1)) {
    count = 0;
    token = strtok(line," ,;\t\n");                                                                      
while (token!=NULL){
    //for (int j = 0;j<(*c);j++){
//printf("token = %s\n",token);
//b = sscanf(line, "%lf", &d1);
b = sscanf(token,"%lf",&d1);
//sscanf(token, "%lf", &arr[line_count][count]);
//count++;
if (b>0){
//printf("%f %d\n",d1,count);
arr[line_count][count]=d1;
//count++;
}
count++;
token = strtok(NULL," ,;\t\n");
if (count==(*c)){break;}   
}
line_count++;
if (line_count==(*r)){break;}
}

fclose(fp1);
return;
}



// Function to calculate the Component density Function

// For a Row of Data
void kumaraCdfMatrix(double *arr, int *c, double *par,double *res){
// Here *arr is each Trivariate Observations.  
  
    for (int j = 0;j<(*c);j++){
      res[j] = 1 - pow((1 - pow(arr[j],par[j])),par[3+j]);
    }
  
  return;
}
// For Full Matrix Data
void kumaraCdfMatrix_1(double **arr, int *r, int *c,double **res, double *par){
 
  for (int i = 0;i<(*r);i++){
    for (int j = 0;j<(*c);j++){
      res[i][j] = 1 - pow((1 - pow(arr[i][j],par[j])),par[3+j]);
    }
  }
  return;
}

// For a Row of Data
void norm_Inv_Matrix(int *c,double *res){
  
    for (int j = 0;j<(*c);j++){
      res[j] = gsl_cdf_gaussian_Pinv(res[j], 1);
      }
  
  return;
  
}

// For Full Matrix Data 
void norm_Inv_Matrix_1(int *r, int *c,double **res){
  for (int i = 0;i<(*r);i++){
    for (int j = 0;j<(*c);j++){
      res[i][j] = gsl_cdf_gaussian_Pinv(res[i][j], 1);
      }
  }
  return;
  
}

// Determinant for 3x3 Matrix
void determinant(double **arr, double *det){

*det = arr[0][0]*(arr[1][1]*arr[2][2]-arr[1][2]*arr[2][1]) - arr[0][1]*(arr[1][0]*arr[2][2]-arr[1][2]*arr[2][0]) + arr[0][2]*(arr[1][0]*arr[2][1]-arr[1][1]*arr[2][0]);

return;
}

// Inverse - Identity for 3x3 Matrix
void inverse(double **arr,int *r, int *c, double **imat, double **res, double *det){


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
      res[i][j] -= imat[i][j];  
    }
  }
  
  return;
}

// For a Row of Data or Trivariate Observations.
void kumaraPDF(double *arr, int *c, double *par,double *res){
*res = 1.0;
for (int i = 0;i<(*c);i++){
(*res) *= (par[i]*par[3+i]*pow(arr[i],(par[i]-1))*pow(1-pow(arr[i],par[i]),par[3+i]-1));
}
return;
}


// For a Row of Data
void gauss_kernel(double *arr, int *r, int *c, double **R, double *res, double *result){
double sum;
for (int i = 0 ;i<(*c);i++){
sum = 0.0;
for (int j = 0 ;j<(*r);j++){
sum += arr[j]*R[j][i];
}
res[i] = sum;
}

sum=0.0;
for (int i = 0;i<(*c);i++){

sum += res[i]*arr[i];

}
*result = sum;

return;
}

// For a Row of Data and for a Row of parameters.
double comp_density(double *x, double *par, int *d, int *np, double **R, double **I,double *res_vector, double **Rmat_res, double *det, double *kum_res, double *gauss_res) {
    gen_Diag_Mat(R, d, d,1);
   // printf("Number of parameters within comp_density() = %d\n",*np);
    
    R[0][1]=R[1][0]=par[*np-3];
    R[0][2]=R[2][0]=par[*np-2];
    R[1][2]=R[2][1]=par[*np-1];
    kumaraCdfMatrix(x, d, par,res_vector);    
    norm_Inv_Matrix(d,res_vector);
    determinant(R, det);    
    inverse(R,d,d,I,Rmat_res,det);
    kumaraPDF(x, d, par,kum_res);    
    gauss_kernel(x, d, d, Rmat_res, res_vector, gauss_res);
        
    return ((1.0/sqrt(fabs(*det)))*exp((-1.0/2.0)*(*gauss_res))*(*kum_res));
}

// E-step function

void E_step(double **arr,int *r,int *c,double **par, double *pi, int g, double **pmat, int *npar,double **Rmat,double **Imat) {
    double * res = (double *)malloc((*c)*sizeof(double));
    if (res==NULL){
    printf(" Result (res) pointer within E_step function is NULL; Memory allocation error; Exit Failure\n");
    return;
  }
   
double **Rmat_res = (double **)malloc((*c) * sizeof(double *));
    if (Rmat_res==NULL){
      printf("Result Matrix of R pointer NULL; Memory allocation error; Exit Failure\n");
      return;
    }
    for (int i = 0; i < (*c); i++) {
      Rmat_res[i] = (double *)malloc((*c) * sizeof(double));
      if (Rmat_res[i]==NULL){
        printf("Result Matrix of R pointer Row(=%d) NULL; Memory allocation error; Exit Failure\n",i);
        return;
      }
    } 
double *det = (double *)malloc(sizeof(double));
    if (det==NULL){
      printf("Determinant (det) pointer NULL; Memory allocation error; Exit Failure\n");
      return;
    }

double *kum_res = (double *)malloc(sizeof(double));
    if (kum_res==NULL){
      printf("Joint Marginal Density Result (kum_res) pointer NULL; Memory allocation error; Exit Failure\n");
      return;
    }

double *gauss_res = (double *)malloc(sizeof(double));
    if (gauss_res==NULL){
      printf("Gaussian Kernel Result (gauss_res) pointer NULL; Memory allocation error; Exit Failure\n");
      return;
    }
double temp=0.0;
    for (int i = 0; i < (*r); i++) {
        for (int j = 0; j < g; j++) {
            //printVector(par[j],npar);
           // printf("Pi[%d] = %f\n",j,pi[j]);
            temp = comp_density(arr[i], par[j],c,npar,Rmat,Imat,res, Rmat_res,det,kum_res,gauss_res);
          //  printf("Component Density function value = %f\n",temp);
//            pmat[i][j] = pi[j] * comp_density(arr[i], par[j],c,npar,Rmat,Imat,res, Rmat_res,det,kum_res,gauss_res);
            pmat[i][j] = pi[j] * temp;    
        }
    }

//printf("Probability Matrix within E-step before summation\n");
//printMatrix(pmat,r,10,&g,0);
//sleep(5);

    double sum;
    for (int i = 0; i < (*r); i++) {
        sum = 0.0;
        for (int j = 0; j < g; j++) {
            sum += pmat[i][j];
        }
       // printf("Sum in E_step = %f\n",sum);
        for (int j = 0; j < g; j++) {
           // printf("%f %f %f\n",pmat[i][j],sum,pmat[i][j]/sum);
            pmat[i][j] /= sum;
        }
   }

//printf("First few rows of Probability Matrix within E-step after summation and division\n");
//printMatrix(pmat,r,10,&g,0);

//sleep(5);

free(det);
det=NULL;
free(kum_res);
kum_res=NULL;
free(gauss_res);
gauss_res=NULL;
for (int i = 0; i < (*c); i++) {
      free(Rmat_res[i]);
      Rmat_res[i]=NULL;
    }
    free(Rmat_res);
    Rmat_res=NULL;
free(res);
res=NULL; 
return;
}





// M-step-1 function

void M_step_1(double **prob_mat, double *pi, int *r, int g) {
    double sum;
    
    for (int j = 0; j < g; j++) {
        sum=0;
        for (int i = 0; i < (*r); i++) {
            sum += prob_mat[i][j];
        }
        pi[j] = sum / (*r);
      }
 
return;
}

void gauss_kernel_1(double **res, int *r, int *c, double **R_inv,double *gauss_res){
  double t = 0.0;
  double *temp = &t, *tmp1 = (double *)malloc(sizeof(double)*(*c));
  if (tmp1==NULL){
    printf("Temporary pointer 1 (tmp1) within gauss_kernel_1 function is NULL; Memory allocation error; Exit Failure\n");
    return;
  }

for (int i = 0;i<(*r);i++){
    *temp = 0.0;
    gauss_kernel(res[i], c, c, R_inv, tmp1, temp);
    gauss_res[i] = *temp;
  }
  
  free(tmp1);
  tmp1=NULL;
  temp=NULL;  
  return;
}

void ln_Marginal_1(double **arr,int *r,int *c,double *par, double *marg_log){
double t1 = 0.0;
  double *temp = &t1;
//*temp=0.0;
//kumaraPDF(double *arr, int *c, double *par,double *res)  
  for (int i = 0;i<(*r);i++){
     kumaraPDF(arr[i], c, par,temp);
     marg_log[i]= log(*temp);
    }
  temp=NULL;  
  return;
}

double logLikelihood_1(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g){

for (int i = 0;i<(*np);i++){
if (par[i]<1){
return INFINITY;
}
}


//printf("Number of Parameters to be estimated = %d\n",*np);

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

double **R_inv_I = (double **)malloc((*c) * sizeof(double *));
    if (R_inv_I==NULL){
      printf("R^-1 - Identity Matrix (R_inv_I) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      R_inv_I[i] = (double *)malloc((*c) * sizeof(double));
      if (R_inv_I[i]==NULL){
        printf("R^-1 - Identity Matrix Pointer (R_inv_I) Row(=%d) NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

kumaraCdfMatrix_1(arr, r,c,res, par);
norm_Inv_Matrix_1(r, c,res);
gen_Diag_Mat(R,c,c,1);
R[0][1] = R[1][0] = pars[*npar-3];
R[0][2] = R[2][0] = pars[*npar-2];
R[1][2] = R[2][1] = pars[*npar-1];
gen_Diag_Mat(I,c,c,1);

double *det1 = (double *)malloc(sizeof(double));
  if (det1==NULL){
    printf("Determinant (det1) pointer within Likelihood_1 function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *det1=0;
 determinant(R, det1);
inverse(R,c,c,I,R_inv_I,det1);

double *marg_log = (double *)malloc((*r)*sizeof(double));
if (marg_log==NULL){
    printf("Logarithm of Marginal Distribution (marg_log) pointer within Likelihood_1 function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
ln_Marginal_1(arr,r,c,par,marg_log);
//ln_Marginal_1(double **arr,int *r,int *c,double *par, double *marg_log)


double * gauss_k_res = (double *)malloc((*r)*sizeof(double));
if (gauss_k_res==NULL){
    printf("Gaussian Kernel Result (gauss_k_res) pointer within Likelihood_1 function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
 gauss_kernel_1(res, r, c, R_inv_I,gauss_k_res);


double lhood=0.0;
for (int i = 0;i<(*r);i++){

lhood += prob_mat[i][g]*((-1.0/2.0)*log(fabs(*det1))+(-1.0/2.0)*(gauss_k_res[i])+marg_log[i]);
}
 //lhood = ((-1)*(*r/2)*(*ln_det)) - (1/2)*(*gauss_k_res) + (*marg_log);


// Free Memory
free(gauss_k_res);
  gauss_k_res=NULL;
  free(marg_log);
  marg_log=NULL;
  free(det1);
  det1=NULL;
  for (int i = 0; i < (*c); i++) {
        free(R_inv_I[i]);
        R_inv_I[i] = NULL;
        }
    free(R_inv_I);
  R_inv_I=NULL;
for (int i = 0; i < (*r); i++) {
      free(res[i]);
      res[i]=NULL;
    }
    free(res);
    res=NULL;
    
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


double logLikelihood_2(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g){

for (int i = 0;i<(*np);i++){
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

double **R_inv_I = (double **)malloc((*c) * sizeof(double *));
    if (R_inv_I==NULL){
      printf("R^-1 - Identity Matrix (R_inv_I) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      R_inv_I[i] = (double *)malloc((*c) * sizeof(double));
      if (R_inv_I[i]==NULL){
        printf("R^-1 - Identity Matrix Pointer (R_inv_I) Row(=%d) NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

double * par_1 = (double *)malloc(sizeof(double)*(*npar-(*np)));
if (par_1==NULL){
 printf("Parameter vector (par_1) pointer within Likelihood_2 function is NULL; Memory allocation error; Exit Failure\n");
return EXIT_FAILURE;
}
for (int i = 0;i<(*npar-(*np));i++){
par_1[i] = pars[i];
}

kumaraCdfMatrix_1(arr, r,c,res, par_1);
norm_Inv_Matrix_1(r, c,res);
gen_Diag_Mat(R,c,c,1);
R[0][1] = R[1][0] = par[0];
R[0][2] = R[2][0] = par[1];
R[1][2] = R[2][1] = par[2];
gen_Diag_Mat(I,c,c,1);

double *det1 = (double *)malloc(sizeof(double));
  if (det1==NULL){
    printf("Determinant (det1) pointer within Likelihood_2 function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
  *det1=0;
 determinant(R, det1);
inverse(R,c,c,I,R_inv_I,det1);

double * gauss_k_res = (double *)malloc((*r)*sizeof(double));
if (gauss_k_res==NULL){
    printf("Gaussian Kernel Result (gauss_k_res) pointer within Likelihood_2 function is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }
 gauss_kernel_1(res, r, c, R_inv_I,gauss_k_res);

double lhood=0.0;
for (int i = 0;i<(*r);i++){

lhood += prob_mat[i][g]*((-1.0/2.0)*log(fabs(*det1))+(-1.0/2.0)*(gauss_k_res[i]));
}
 //lhood = ((-1)*(*r/2)*(*ln_det)) - (1/2)*(*gauss_k_res) + (*marg_log);


// Free Memory
free(gauss_k_res);
  gauss_k_res=NULL;
  free(det1);
  det1=NULL;
    free(par_1);
    par_1=NULL;
  for (int i = 0; i < (*c); i++) {
        free(R_inv_I[i]);
        R_inv_I[i] = NULL;
        }
    free(R_inv_I);
  R_inv_I=NULL;
for (int i = 0; i < (*r); i++) {
      free(res[i]);
      res[i]=NULL;
    }
    free(res);
    res=NULL;
    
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

// M_step_2 function
     
void M_step_2(double **data, double **prob_mat, double **par, int *r, int *c, int *npar, int g){

// Cited from the C-version of "Nelder-Mead Algorithm" in testmin.c file

    const double abstol = 1e-20; //Absolute Tolerance /
	const double reltol = 1e-20; //Relative Tolerance/
	const double alp  = 1.0; // default  reflection factor * /
	const double bet   = 0.5; // default contraction factor * /
	const double gamma  = 2.0; // default expansion factor * /
	const int    trc    = 0;   // trace off * /    

    int fail, fncnt, maxit=10000; 
    int *np = (int *)malloc(sizeof(int));
    if (np==NULL){
         printf("Number of Parameters (np) pointer NULL; Memory allocation error; Exit Failure\n");
        return;
        }
    int *np1 = (int *)malloc(sizeof(int));
    if (np1==NULL){
        printf("Number of Parameters (np1) pointer NULL; Memory allocation error; Exit Failure\n");
        return;
        }
*np = (*npar)-3; *np1 = (*npar)-6;
	double fmin;
    double *final = (double *)malloc((*np)*sizeof(double));
    double *init = (double *)malloc((*np)*sizeof(double));    
    if (final==NULL){
printf("Parameter Vector (final) pointer NULL; Memory allocation error; Exit Failure\n");
return;
}
if (init==NULL){
printf("Parameter Vector (initial) pointer NULL; Memory allocation error; Exit Failure\n");
return;
}     
double *final_1 = (double *)malloc((*np1)*sizeof(double));
double *init_1 = (double *)malloc((*np1)*sizeof(double));
 if (final_1==NULL){
printf("Parameter Vector (final_1) pointer NULL; Memory allocation error; Exit Failure\n");
return;
 } 
if (init_1==NULL){ 
printf("Parameter Vector (init_1) pointer NULL; Memory allocation error; Exit Failure\n"); 
return;
}

for (int i = 0;i<g;i++){

// ***** CM-step-1 *********
printf("CM-step-1 commences for component = %d\n",i);
for (int j = 0;j<(*np);j++){
init[j] = par[i][j];
}
printf("Initial Vector for Maximization of Marginal %d parameters\n",*np);
printVector(init,np);

nelder_mead_min_v2(np, init, final, &fmin, logLikelihood_1, &fail, abstol, reltol, data, alp, bet, gamma, trc, &fncnt, maxit,r,c,par[i],prob_mat,npar,i);
//logLikelihood_1(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g)

for (int j = 0; j < (*np); j++) {
printf("sol[%d] = %f ",j, final[j]);// Cited from nelder_mean.c code
par[i][j] = final[j];
}
printf("min value = %f\n", fmin);
printf("\n CM-step-1 ENDS for component = %d\n",i);
// ******** End of CM-step-1 ***********

fmin=0.0;

// ******* CM-step-2 ***********
printf("CM-step-2 commences for component = %d\n",i);
for (int j = 0;j<(*np1);j++){
init_1[j] = par[i][6+j];
}
printf("Initial Vector for Maximization of Copula distribution %d parameters\n",*np1);
 printVector(init_1,np1);
nelder_mead_min_v2(np1, init_1, final_1, &fmin, logLikelihood_2, &fail, abstol, reltol, data, alp, bet, gamma, trc, &fncnt, maxit,r,c,par[i],prob_mat,npar,i);

for (int j = 0; j < (*np1); j++){
 printf("sol[%d] = %f ",j, final_1[j]);// Cited from nelder_mean.c code
par[i][6+j] = final_1[j];
}
printf("min value = %f\n", fmin);
printf("\nCM-step-2 ENDS for component = %d\n",i);
// ******** End of CM-step-2 ************

}

//Free Memory

free(np);
np=NULL;
free(np1);
np1=NULL;
free(init);
init=NULL;
free(final);
final=NULL;
free(init_1);
init_1=NULL;
free(final_1);
final_1=NULL;
return;
}



double logLikelihood(double **par, double **arr, int *r, int *c, double **prob_mat, int *npar, int g, double *pi, double **R, double **I){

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

double **R_inv_I = (double **)malloc((*c) * sizeof(double *));
    if (R_inv_I==NULL){
      printf("R^-1 - Identity Matrix (R_inv_I) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*c); i++) {
      R_inv_I[i] = (double *)malloc((*c) * sizeof(double));
      if (R_inv_I[i]==NULL){
        printf("R^-1 - Identity Matrix Pointer (R_inv_I) Row(=%d) NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

double *det1 = (double *)malloc(sizeof(double));
if (det1==NULL){
 printf("Determinant (det1) pointer within Likelihood_1 function is NULL; Memory allocation error; Exit Failure\n");
return EXIT_FAILURE;
}

double *marg_log = (double *)malloc((*r)*sizeof(double));
if (marg_log==NULL){
printf("Logarithm of Marginal Distribution (marg_log) pointer within Likelihood_1 function is NULL; Memory allocation error; Exit Failure\n     ");
return EXIT_FAILURE;
}

double * gauss_k_res = (double *)malloc((*r)*sizeof(double));
if (gauss_k_res==NULL){
printf("Gaussian Kernel Result (gauss_k_res) pointer within Likelihood_1 function is NULL; Memory allocation error; Exit Failure\n");
return EXIT_FAILURE;
}

double lhood=0.0;

for (int i = 0;i<g;i++){
*det1 = 0;
kumaraCdfMatrix_1(arr, r,c,res, par[i]);
norm_Inv_Matrix_1(r, c,res);
gen_Diag_Mat(R,c,c,1);
 R[0][1] = R[1][0] = par[i][*npar-3];
R[0][2] = R[2][0] = par[i][*npar-2];
R[1][2] = R[2][1] = par[i][*npar-1];
determinant(R, det1);
 inverse(R,c,c,I,R_inv_I,det1);
ln_Marginal_1(arr,r,c,par[i],marg_log);
gauss_kernel_1(res, r, c, R_inv_I,gauss_k_res);
//lhood = 0.0;

for (int j = 0;j<(*r);j++){
lhood += prob_mat[j][i]*(log(pi[i])+((-1.0/2.0)*log(fabs(*det1))+(-1.0/2.0)*(gauss_k_res[j])+marg_log[j]));
}
}

//lhood = ((-1)*(*r/2)*(*ln_det)) - (1/2)*(*gauss_k_res) + (*marg_log);


// Free Memory
free(gauss_k_res);
  gauss_k_res=NULL;
  free(marg_log);
  marg_log=NULL;
  free(det1);
  det1=NULL;
  for (int i = 0; i < (*c); i++) {
        free(R_inv_I[i]);
        R_inv_I[i] = NULL;
        }
    free(R_inv_I);
  R_inv_I=NULL;
for (int i = 0; i < (*r); i++) {
      free(res[i]);
      res[i]=NULL;
    }
    free(res);
    res=NULL;
return (lhood);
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



void printVector(double *arr,int *size){
  for (int i = 0;i<(*size);i++){
    printf("%f ",arr[i]);
  }
  printf("\n");
  return;
}

void printMatrix(double **arr, int *nrow,int r, int *c, int tail){
  if (!tail){
  for (int i = 0;i<(r);i++){
    for (int j = 0;j<(*c);j++){
      printf("%f ",arr[i][j]);
    }
    printf("\n");
  }
  }
  else {
    for (int i = (*nrow-1)-(r)+1;i<(*nrow);i++){
      for (int j = 0;j<(*c);j++){
        printf("%f ",arr[i][j]);
      }
      printf("\n");
    }
  }
  return;
}

// Generate Diagonal Matrix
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


// ***********************************************************************************************



// *************************** Main function for using E-M algorithm *****************************

int main(void){ 
  
// Load your image RGB data in a text file into a 2D array 'matrix' and get the dimensions of that matrix.

//const char *txt_file_path = "/home/user123/STAT6800_F24_Codes/Project/MLE_snedecorMural_RGBdata.2_v6.txt";
const char *txt_file_path = "/home/user123/STAT6800_F24_Codes/Project/data_sim_RGB_R_v3.txt";
int *row = (int *)malloc(sizeof(int)), *col = (int *)malloc(sizeof(int));
    if (row==NULL || col==NULL){
      printf("Either row or col pointer NULL or both; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    *row = 0; *col = 0;
    printf("Source of Data txt file\n");
    printf("%s\n",txt_file_path);
  //  printf("Rows = %d ; Columns = %d\n",*row,*col);
    
    checkDim(txt_file_path,row,col);
    printf("Fetched Dimensions from the Data txt file\n");
    
    printf("Rows = %d ; Columns = %d\n",*row,*col);

// Allocating Pixel data in a 2d array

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

printf("Head of Data Matrix, showing first %d rows\n",10);
    printMatrix(matrix,row,10,col,0);
    printf("Tail of Data Matrix, showing Last %d rows\n",10);
    printMatrix(matrix,row,10,col,1);


     

// *************************************** 
  // Parameter Declaration and Initialization.
    
  /* // Mean Vectors for all components or groups are assumed to be ZERO.
  
    double *mu = (double *)malloc(sizeof(double)*(*col));
    if (mu==NULL){
      printf("Mean Vector (mu) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    printf("Mean \"mu\" vector\n");
    printVector(mu,col);
*/  

printf("Initial Parameter Values\n");

int grp = G; // Variable declaration of number of components or groups.

printf("Number of components in the mixture model = %d\n",grp);

// Number of parameters for each component or group.
 int *npar = (int *) malloc(sizeof(int));
      if (npar==NULL){
        printf("Number of Parameters (npar) pointer NULL; Memory allocation error; Exit Failure\n");
        return EXIT_FAILURE;
      }
    *npar = NPAM;// Number of Parameters of the model. 
 printf("Number of parameters in the mixture model = %d\n",*npar);

// Each row of Parameter Matrix has the following form: (\alpha_1,\alpha_2,\alpha_3,\beta_1,\beta_2,\beta_3,\rho_{12},\rho_{13},\rho_{23})
 
// Parameter Matrix across all Groups
double **par = (double **)malloc(grp * sizeof(double *));
    if (par==NULL){
      printf("Parameter Matrix par pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < grp; i++) {
      par[i] = (double *)malloc((*npar) * sizeof(double));
      if (par[i]==NULL){
        printf("Parameter Matrix par Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }

//Initializaing Parameter Matrix Values.
//double par1[] = {0.1,0.1,0.1,0.2,0.2,0.2,0.01,0.01,0.01};
// double par1[] = {0.184810,0.397046,0.426236,0.874712,0.708043,0.553045,-0.193505, -0.967325,0.233445};
//double par1[] = {0.184810,0.397046,0.426236,0.874712,0.708043,0.553045,-0.967325,0.233445,  -0.193505};
//double par1[] = {1.01,1.02,1.03,1.10,1.11,1.12,0.01,0.02,0.03};
/*
for (int i = 0;i<grp;i++){
for (int j = 0;j<(*npar);j++){
//par[i][j]=par1[j];
par[i][j] = (((i<7)?((j+1.0)/(16.0-i)):((j+1.0)/(i+3.5)))*par1[j]) + par1[j];
}
}
*/
createMatrix_file("Kmeans_Pars_Values.out",par,&grp,npar);

// Display Initial values of Parameter Matrix.
printf("Display Initial values of Parameter Matrix\n");
 printMatrix(par,&grp,G,npar,0);


/*
// Final Parameter Matrix across all groups
double **par_final = (double **)malloc(G * sizeof(double *));
    if (par_final==NULL){
      printf("Final Parameter Matrix par_final pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < G; i++) {
      par_final[i] = (double *)malloc((*npar) * sizeof(double));
      if (par_final[i]==NULL){
        printf("Final Parameter Matrix par_final Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }
*/
    // Correlation Matrix of dimensions col-by-col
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
    
    // Identity Matrix of dimensions col-by-col    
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
    //generate col-by-col Identity Matrix.
    gen_Diag_Mat(Imat, col, col,1);
    printf("Identity Matrix used in the Model\n");
    printMatrix(Imat,col,3,col,0);

    // Parameter pi vector
    double *pi = (double *) malloc(grp * sizeof(double));
    if (pi==NULL){
    printf("pi vector pointer is NULL; Memory allocation error; Exit Failure\n");
    return EXIT_FAILURE;
  }


//    for (int i = 0;i<grp;i++){
  //      pi[i]=1.0/grp;
   // }

FILE *fp = fopen("Kmeans_Pi_values.out","r");
if (!fp){
fprintf(stderr, "Error opening File\n");
return EXIT_FAILURE;
}

char line[MAX_LINE_LENGTH];
  int count,b=0, stat=0;
  double d1;
    char *token = NULL;
  while (fgets(line, sizeof(line), fp)){
    count = 0;
    token = strtok(line," ,;\t\n");                                                                      
while (token!=NULL){
b = sscanf(token,"%lf",&d1);
if (b>0 && count<(grp) && d1>=0 && d1<=1){
//printf("%f %d\n",d1,count);
pi[count]=d1;
count++;
}
token = strtok(NULL," ,;\t\n");
if (count==grp){stat=1;break;}   
}
if (stat){break;}
}
fclose(fp);


    // Print Initial Pi-vector values.
    printf("Initial pi-vector in the Model\n");
    printVector(pi,&grp);

    
    double **prob_matrix = (double **)malloc((*row) * sizeof(double *));
    if (prob_matrix==NULL){
      printf("Probability Matrix (prob_matrix) pointer NULL; Memory allocation error; Exit Failure\n");
      return EXIT_FAILURE;
    }
    for (int i = 0; i < (*row); i++) {
      prob_matrix[i] = (double *)malloc(grp * sizeof(double));
      if (prob_matrix[i]==NULL){
        printf("Probability Matrix (prob_matrix) Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
      }
    }
   // printf("First %d Rows of the Initial Probability Matrix\n",10);
   // printMatrix(prob_matrix,row,10,&grp,0);
    
 // End of Parameter declaration and initialization   
    
sleep(3);

// ****** Computation of EM algorithm ***********

int max_iter = MAXITER, status = 0, cnt=0, *gr = &grp;
double init_logLhood = 0.0, final_logLhood = 0.0, tol=1e-10;

    // Iterate until convergence
    for (int iter = 0; iter < max_iter; iter++) {

        printf("Iteration = %d\n",iter+1);
        init_logLhood = logLikelihood(par, matrix, row, col, prob_matrix, npar, grp, pi, Rmat, Imat);        

        // E-step
        printf("Beginning of E-step\n");
        E_step(matrix,row,col,par, pi, grp, prob_matrix, npar,Rmat,Imat);
     // E_step(double **arr,int *r,int *c,double **par, double *pi, int g, double **pmat, int *npar,double **Rmat,double **Imat);
        printf("End of E-step\n");
        
        printf("First %d Rows of the Probability Matrix after iteration = %d\n",10,iter+1);
        printMatrix(prob_matrix,row,10,&grp,0);
        printf("Last %d Rows of the Probability Matrix after iteration = %d\n",10,iter+1);
         printMatrix(prob_matrix,row,10,&grp,1);
            
        // M-step -1
        printf("Beginning of M-step-1\n");
        M_step_1(prob_matrix, pi, row, grp);
        printf("Probability of each component pi vector after iteration = %d\n",iter+1);
        printVector(pi,&grp);
        printf("End of M-step-1\n");
        // M-step -2
        printf("Beginning of M-step-2\n");
         M_step_2(matrix, prob_matrix, par, row, col, npar, grp);
printf("Display Estimated values of Parameter Matrix after Iteration = %d\n",iter+1);
 printMatrix(par,gr,G,npar,0);        
        printf("End of M-step-2\n");
        // Check for convergence
        printf("Checking convergence\n");

        final_logLhood = logLikelihood(par, matrix, row, col, prob_matrix, npar, grp, pi, Rmat, Imat);
        printf("Initial LogLikelihood of Complete Data = %f\n",init_logLhood);
         printf("Final LogLikelihood of Complete Data = %f\n",final_logLhood);
    //    if ((fabs(final_logLhood-init_logLhood)<=tol)||(fabs((final_logLhood-init_logLhood)/init_logLhood)<=tol)){
//if (((final_logLhood-init_logLhood)<=tol)||(((final_logLhood-init_logLhood)/init_logLhood)<=tol)){
if ((((final_logLhood-init_logLhood)/init_logLhood)<=tol)){
            status = 1;
             cnt = iter+1;
             break;   
            }
        cnt = iter+1;
        printf("End of Iteration = %d\n",iter+1);
    }

// cnt = iter;

// *************************************************

// ********* Output Results ***********************

int num_print_row = 20;
    if (!status || cnt==max_iter){
        printf("EM Algorithm did NOT CONVERGE within tolerance limit = %0.12f or MAX Limit = %d Reached\n",tol,cnt);
        printf("Following are the Results from the Last Iteration\n");
        printf("First %d Rows of Responsibility or Probability Matrix\n",num_print_row);
         printMatrix(prob_matrix,row,num_print_row,gr,0);
        printf("Last %d Rows of Responsibility or Probability Matrix\n",num_print_row);
          printMatrix(prob_matrix,row,num_print_row,gr,1);
        printf("Parameter Matrix\n");
        printMatrix(par,gr,grp,npar,0);
        printf("Pi vector\n");
        printVector(pi,gr);   
    }

    if (status){
        printf("EM Algorithm CONVERGED within tolerance limit = %0.12f \n",tol);
        printf("Following are the Results from the Last Iteration at iteration number = %d\n",cnt);
         printf("First %d Rows of Responsibility or Probability Matrix\n",num_print_row);
        printMatrix(prob_matrix,row,num_print_row,gr,0);
        printf("Last %d Rows of Responsibility or Probability Matrix\n",num_print_row);
        printMatrix(prob_matrix,row,num_print_row,gr,1);
         printf("Parameter Matrix\n");
        printMatrix(par,gr,grp,npar,0);
        printf("Pi vector\n");
        printVector(pi,gr);
        }

// Storing the Results in data files

FILE *fp1 = fopen("EM_Pars_result.out","w");
if (fp1==NULL) {
    fprintf(stderr, "Error opening .out file:\n");
    return EXIT_FAILURE;
  }
//fprintf(fp1,"alpha_1,alpha_2,alpha_3,beta_1,beta_2,beta_3,rho_{12},rho_{13},rho_{23}\n");
for (int i = 0;i<(*gr);i++){
for (int j = 0;j<(*npar);j++){
if (j<(*npar-1)){
fprintf(fp1,"%f ",par[i][j]);
}
else {
 fprintf(fp1,"%f\n",par[i][j]);
}
}
//fprintf(fp1,"\n");
} 
fclose(fp1);

FILE *fp2 = fopen("EM_Prob_Matrix.out","w");
if (fp2==NULL){
fprintf(stderr, "Error opening .out file:\n");
return EXIT_FAILURE;
}
for (int i = 0;i<(*row);i++){
for (int j = 0;j<(*gr);j++){
fprintf(fp2,"%f ",prob_matrix[i][j]);
}
fprintf(fp2,"\n");
}
fclose(fp2);

FILE *fp3 = fopen("EM_Prob_Component.out","w");
if (fp3==NULL){
fprintf(stderr, "Error opening .out file:\n");
return EXIT_FAILURE;
}
for (int i = 0;i<(*gr);i++){
fprintf(fp3,"%f ",pi[i]);
}
fprintf(fp3,"\n");
fclose(fp3);


// **********************************************

   //******** Free allocated memory **********
token=NULL;
fp3=NULL;
fp2=NULL;
fp1=NULL;
gr=NULL;
for (int i = 0; i < (*row); i++) {
      free(prob_matrix[i]);
      prob_matrix[i]=NULL;
    }
    free(prob_matrix);
    prob_matrix=NULL;
    free(pi);
    pi=NULL;
    for (int i = 0;i<grp;i++){
        free(par[i]);
        par[i]=NULL;
    }    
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

// ********************************************

    
    return EXIT_SUCCESS;
}

// ************************* End of Main Function *******************************


