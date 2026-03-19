
/*

   To compile: 

   gcc -c compute.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

// To check for memory leaks.
gcc -c compute.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -fsanitize=address

*/


#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include "as241_sep25.h"

//***************** MLE Single Component Functions

// 1 - pow(1 - pow(MIN(MAX(q, 0), 1), a), b);
void kumaraCdfMatrix_MLE(double **arr, int *r, int *c,double **res, double *a, int num_a, double *b,int num_b){
    if (((*c)!=(num_a)) || ((*c)!=(num_b))){
        printf("Wrong number of alpha or beta parameters with number of columns in Data Matrix.\n");
        return;
    }
    for (int i = 0;i<(*r);i++){
        for (int j = 0;j<(*c);j++){
            //res[i][j] = 1 - pow((1 - pow(arr[i][j],a[j])),b[j]);
			res[i][j] = 1 - pow(1 - pow(fmin(fmax(arr[i][j],0),1),a[j]),b[j]);
        }
    }
    return;
}

void norm_Inv_Matrix_MLE(int *r, int *c,double **res){
    for (int i = 0;i<(*r);i++){
        for (int j = 0;j<(*c);j++){
            //res[i][j] = gsl_cdf_gaussian_Pinv(arr[i][j], 1.0);
            //res[i][j] = gsl_cdf_gaussian_Pinv(res[i][j], 1);
            //res[i][j] = gsl_cdf_ugaussian_Pinv(res[i][j]);
			res[i][j] = r8_normal_01_cdf_inverse(res[i][j]);
        }
    }
    return;

}


// 3x3 Matrix Determinant.
//void determinant(double **arr,int *r, int *c, double *det, double *ln_det){
void determinant_MLE(double **arr,double *det, double *ln_det){  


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
void inverse_MLE(double **arr,int *r, int *c, double **imat, gsl_matrix *result, double *det){ 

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
    //    printf("Marginal Distribution log-vaue=%f\n",*marg_log);
    return;
}


void gauss_kernel_MLE(double **res, int *r, int *c,gsl_matrix *R_inv,double *gauss_res){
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

    kumaraCdfMatrix_MLE(arr, r,c,res, alpha, 3, beta,3);
    norm_Inv_Matrix_MLE(r, c,res);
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
    determinant_MLE(R,det,ln_det);

    printf("Determinant of R from logLikelihood_cop function = %f\n",*det);
    printf("Natural Logarithm of R from logLikelihood_cop function = %f\n",*ln_det);


    gsl_matrix *R_inv_I = gsl_matrix_alloc(*c, *c);
    if (R_inv_I==NULL){
        printf("R-inverse minus Identity Matrix (R_inv_I) pointer within Likelihood function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
        return EXIT_FAILURE;
    }
    //inverse(R,c,c,I,R_inv_I);
    inverse_MLE(R,c,c,I,R_inv_I,det);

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
    gauss_kernel_MLE(res,r,c, R_inv_I,gauss_k_res);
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


double logLikelihood_marg(int *npar, double *par, double **arr, int *r, int *c, int *np, double *par1){

    printf("Number of Marginal Parameters = %d , Total Number of Parameters = %d\n",*npar, *np);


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

    kumaraCdfMatrix_MLE(arr, r,c,res, alpha, 3, beta,3);
    norm_Inv_Matrix_MLE(r, c,res);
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
    determinant_MLE(R,det,ln_det);

    printf("Determinant of R from logLikelihood_marg function = %f\n",*det);
    printf("Natural Logarithm of R from logLikelihood_marg function = %f\n",*ln_det);


    gsl_matrix *R_inv_I = gsl_matrix_alloc(*c, *c);
    if (R_inv_I==NULL){
        printf("R-inverse minus Identity Matrix (R_inv_I) pointer within Likelihood function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
        return EXIT_FAILURE;
    }
    //inverse(R,c,c,I,R_inv_I);
    inverse_MLE(R,c,c,I,R_inv_I,det);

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
    gauss_kernel_MLE(res,r,c, R_inv_I,gauss_k_res);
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

    kumaraCdfMatrix_MLE(arr, r,c,res, alpha, 3, beta,3);
    norm_Inv_Matrix_MLE(r, c,res);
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
    determinant_MLE(R,det,ln_det);

    printf("Determinant of R from logLikelihood_1 function = %f\n",*det);
    printf("Natural Logarithm of R from logLikelihood_1 function = %f\n",*ln_det);


    gsl_matrix *R_inv_I = gsl_matrix_alloc(*c, *c);
    if (R_inv_I==NULL){
        printf("R-inverse minus Identity Matrix (R_inv_I) pointer within Likelihood function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
        return EXIT_FAILURE;
    }
    //inverse(R,c,c,I,R_inv_I);
    inverse_MLE(R,c,c,I,R_inv_I,det);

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
    gauss_kernel_MLE(res,r,c, R_inv_I,gauss_k_res);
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


double logLikelihood_MLE(double *par,int *npar, double **arr, int *r, int *c,double **res,double *alpha, double *beta, double *rho, double **R, double **I){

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

    kumaraCdfMatrix_MLE(arr, r,c,res, alpha, 3, beta,3);
    *rw1 = 6;
    printf("Kumarswamy CDF Matrix of the first %d rows\n",*rw1);
    printMatrix(res, r, *rw1, c, 0);
    printf("Kumarswamy CDF Matrix of the Last %d rows\n",*rw1);
    printMatrix(res, r, *rw1, c, 1);

    norm_Inv_Matrix_MLE(r, c,res);
    printf("Normal CDF Inverse Matrix of the first %d rows\n",*rw1);
    printMatrix(res, r, *rw1, c, 0);
    printf("Normal CDF Inverse Matrix of the Last %d rows\n",*rw1);
    printMatrix(res, r, *rw1, c, 1);

    gen_Diag_Mat(R,c,c,1);
    R[0][1] = R[1][0] = rho[0];
    R[0][2] = R[2][0] = rho[1];
    R[1][2] = R[2][1] = rho[2];

    printf("Correlation Matrix\n");
    printMatrix(R, c, *c, c, 0);
    printf("Identity Matrix\n");
    printMatrix(I, c, *c, c, 0);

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
    determinant_MLE(R,det,ln_det);  

    printf("Determinant = %f, log-determinant = %.9f, and log[det] = %f\n",*det,*ln_det,log(fabs(*det)));


    //compute Inverse of R and compute Compute R^-1 - I

    gsl_matrix *R_inv_I = gsl_matrix_alloc(*c, *c);
    if (R_inv_I==NULL){
        printf("R-inverse minus Identity Matrix (R_inv_I) pointer within Likelihood function (using gsl_matrix) is NULL; Memory allocation error; Exit Failure\n");
        return EXIT_FAILURE;
    }
    inverse_MLE(R,c,c,I,R_inv_I,det);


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
    gauss_kernel_MLE(res,r,c, R_inv_I,gauss_k_res);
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

// ***** End of Functions for MLE Single Component.






// ********************** EM algorithm functions *****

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

double logLikelihood_1_EM(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g){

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


double logLikelihood_EM(double **par, double **arr, int *r, int *c, double **prob_mat, int *npar, int g, double *pi, double **R, double **I){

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

// ***** End of EM algorithm functions ******
