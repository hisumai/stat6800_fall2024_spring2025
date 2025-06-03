/*
 * Code to compute the Quantile, Cumulative Distribution Function, Density Function, Generate Random observations from the Marginal Distribution, which is Kumaraswamy Distrbution, in this case.
 *
 * // To compile to a (.o) object file.
 * gcc -c marginal.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 *
 * // To create debugging symbols for gnu or valgrind
 * gcc -c marginal.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g
 * OR
 * gcc -o marginal marginal.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g
 * 
 * // To use -fsanitize=address flag
 * gcc -o marginal marginal.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -fsanitize=address -fno-omit-frame-pointer
 *
 * // To create executable file.
 * gcc -o marginal marginal.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 *
 * // To use valgrind
 * valgrind --tool=memcheck --leak-check=yes --show-reachable=yes --num-callers=20  --track-fds=yes --track-origins=yes -v ./marginal
 * 
 *
 *
 * */



//#include <stdio.h>
//#include <stdlib.h>
//#include <math.h>

#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include "MLE_new_v1.h"
#include "marginal.h"

// Note here: Marginal Distribution here is Kumaraswamy Distribution.

// **** Structure Definition ***

typedef struct realdata{
    int n;
    int col;
    double **x;
    double *xvec;
    int *np;
    double *par;
} RealData;


// ****** End of Structure Definition ******


void qMarginal(double *p, double *res, int *p_len, double a, double b){
    for (int i = 0;i<(*p_len);i++){
        if (p[i]<0 || p[i]>1){
            res[i]= NAN;
        }
        else {
            res[i] = pow(1 - pow((1 - p[i]),(double)(1 / b)),(double)(1 / a));            
        }
    }
    return;
}

void pMarginal(double *q, double *res, int *q_len, double a, double b){
    for (int i = 0;i<(*q_len);i++){
        res[i] = 1 - pow(1 - pow(fmin(fmax(q[i], 0), 1),a),b);
    }
    return;
}


void dMarginal(double *x, double *res, int *x_len, double a, double b){
    for (int i = 0;i<(*x_len);i++){
        res[i] = a*b*(pow(fmin(fmax(x[i], 0), 1),(a - 1)))*(pow(1 - pow(fmin(fmax(x[i], 0), 1),a),(b - 1)));
    }
    return;    
}

void rMarginal(double *res, int n, double a, double b){
    double *p;
    p = create_1D_array(&n);
    struct timeval tv;
    gettimeofday(&tv,0);
    unsigned long newSeed = tv.tv_sec + tv.tv_usec;
    const gsl_rng_type * T;
    gsl_rng * r;
    gsl_rng_env_setup();
    T = gsl_rng_ranlxs2;
    //T = gsl_rng_taus2;
    r = gsl_rng_alloc(T);
    gsl_rng_set(r, newSeed);
    printf("generator type: %s\n", gsl_rng_name(r));
    printf("Default seed = %lu\n", gsl_rng_default_seed);
    printf("New seed value = %lu\n",newSeed);
    for (int i = 0;i<n;i++){
        p[i] = gsl_rng_uniform_pos(r);
    }
    gsl_rng_free(r);
    printVector(p,&n);
    printf("Array above randomly generated in (0,1)\n");
    qMarginal(p, res, &n, a, b);
    free_1D_array(p);
    return;
}

void matvec_product(double **mat, int *r, int *c, double *vec, int *vec_size, double *res, int *res_size){
    if ((*c)!=(*vec_size)){
        fprintf(stderr,"Mismatch between Matrix Column Dimension and Input Vector Length Dimension.\n");
        return;
    } else if ((*r)!=(*res_size)){
        fprintf(stderr,"Mismatch between Matrix Row Dimension and Resultant Vector Length Dimension.\n");
        return;
    } else {
        double sum;
        for (int i = 0;i<(*res_size);i++){
            sum = 0;
            for (int j = 0;j<(*c);j++){
                sum += mat[i][j]*vec[j];
            }
            res[i] = sum;
        }
        return;
    }
}

void matvec_product_gsl(gsl_matrix *mat, int *r, int *c, gsl_vector *vec, int *vec_size, gsl_vector *res, int *res_size, int low_tri){
    if ((*c)!=(*vec_size)){
        fprintf(stderr,"Mismatch between Matrix Column Dimension and Input Vector Length Dimension.\n");
        return;
    } else if ((*r)!=(*res_size)){
        fprintf(stderr,"Mismatch between Matrix Row Dimension and Resultant Vector Length Dimension.\n");
        return;
    } else {
        double sum;
        gsl_vector *temp = gsl_vector_alloc((size_t)(*c));
        gsl_vector_memcpy(temp, vec);
        int col = (!low_tri)?(*c):(-1);
        for (int i = 0;i<(*res_size);i++){
            sum = 0;
            if (col==-1 || low_tri) {col = i+1;}
            for (int j = 0;j<(col);j++){
                //  printf(" gsl_matrix_get(mat,i,j) = %f , gsl_vector_get(vec,j) = %f, gsl_vector_get(temp,j) = %f\n",gsl_matrix_get(mat,i,j),                             gsl_vector_get(vec,j), gsl_vector_get(temp,j));
                sum += gsl_matrix_get(mat,i,j)*gsl_vector_get(temp,j);
            }
            gsl_vector_set(res,i,sum);
        }
        gsl_vector_free(temp);    
        return;
    }
}



void rMarginalGaussianCopula(double **data, int n, int col, double *a_vec, double *b_vec, double **R_mat){
    struct timeval tv;
    gettimeofday(&tv,0);
    unsigned long newSeed = tv.tv_sec + tv.tv_usec;
    const gsl_rng_type * T;
    gsl_rng * r;
    gsl_rng_env_setup();
    T = gsl_rng_ranlxs2;
    r = gsl_rng_alloc(T);
    gsl_rng_set(r, newSeed);
    double **res = create_2D_array(&n,&col);
    gsl_vector *mu = gsl_vector_alloc((size_t)col);
    gsl_vector_set_zero(mu);
    gsl_vector *r_mvrnorm_vec = gsl_vector_alloc((size_t)col);
    gsl_matrix *rmat = gsl_matrix_alloc((size_t)col, (size_t)col);
    Copy_Matrix_Data(R_mat, NULL, NULL, rmat, &col, &col);
    printMatrix(R_mat,&col,col,&col,0);
    //printMatrix_gsl(rmat,&col,col,&col,0);
    gsl_linalg_cholesky_decomp1(rmat);
    printf("After Cholesky Decomposition\n");
    printMatrix_gsl(rmat,&col,col,&col,0);
    gsl_matrix *rmat_1 = gsl_matrix_alloc((size_t)col, (size_t)col);
    Copy_Matrix_Data(NULL, rmat, NULL, rmat_1, &col, &col);
    gsl_matrix_set(rmat_1,0,1,gsl_matrix_get(rmat,1,0));
    gsl_matrix_set(rmat_1,0,2,gsl_matrix_get(rmat,2,0));
    gsl_matrix_set(rmat_1,1,2,gsl_matrix_get(rmat,2,1));
    //printMatrix_gsl(rmat_1,&col,col,&col,0);
    gsl_vector *r_mvrnorm_vec_1 = gsl_vector_alloc((size_t)col);
    double *res_1, *data_1;
    res_1 = create_1D_array(&col);
    data_1 = create_1D_array(&col);
    int num = 1;
    for (int i = 0;i<n;i++){
        gsl_ran_multivariate_gaussian(r, mu, rmat, r_mvrnorm_vec);
        //  printf("r_mvr_norm\n");
        // printVector_gsl(r_mvrnorm_vec,&col);
        gsl_vector_memcpy(r_mvrnorm_vec_1, r_mvrnorm_vec);
        // printf("r_mvr_norm_1\n");
        // printVector_gsl(r_mvrnorm_vec_1,&col);
        matvec_product_gsl(rmat, &col, &col, r_mvrnorm_vec, &col, r_mvrnorm_vec, &col,1);
        // printf("chloesky(rmat)*r_mvr_norm using Lower Triangular Matrix\n");
        // printVector_gsl(r_mvrnorm_vec,&col);
        gsl_vector_add(r_mvrnorm_vec,mu);
        //  printVector_gsl(r_mvrnorm_vec,&col);
        matvec_product_gsl(rmat_1, &col, &col, r_mvrnorm_vec_1, &col, r_mvrnorm_vec_1, &col,0);
        //  printf("chloesky(rmat_1)*r_mvr_norm_1\n");
        //  printVector_gsl(r_mvrnorm_vec_1,&col);
        gsl_vector_add(r_mvrnorm_vec_1,mu);
        //  printVector_gsl(r_mvrnorm_vec_1,&col);
        for (int j = 0;j<col;j++){
            res[i][j] = gsl_vector_get(r_mvrnorm_vec,(size_t)j);
            res_1[j] = gsl_vector_get(r_mvrnorm_vec_1,(size_t)j);
            //printf("res[i]\n");
            //printVector(res[i],&col);
            res[i][j] = gsl_cdf_gaussian_P(res[i][j], 1);
            res_1[j] = gsl_cdf_gaussian_P(res_1[j], 1);
            qMarginal(&res[i][j], &data[i][j], &num, a_vec[j], b_vec[j]);
            qMarginal(&res_1[j], &data_1[j], &num, a_vec[j], b_vec[j]);
            //printf("data[i]\n");
            //printVector(data[i],&col);
        }
        //printf("res[%d]\n",i);
        //printVector(res[i],&col);
        //printf("data[%d]\n",i);
        //printVector(data[i],&col);
        //printf("res_1[%d]\n",i);
        //printVector(res_1,&col);
        //printf("data_1[%d]\n",i);
        //printVector(data_1,&col);
    }
    free_1D_array(data_1);
    free_1D_array(res_1);
    gsl_vector_free(r_mvrnorm_vec_1);
    gsl_matrix_free(rmat_1);
    gsl_matrix_free(rmat);
    gsl_vector_free(r_mvrnorm_vec);
    gsl_vector_free(mu);
    free_2D_array(res,&n);
    gsl_rng_free(r);
    return;
}

double llhood_Marginal(double *x, int *x_len, double a, double b){
    double result = (*x_len)*(log(a) + log(b)),temp1=0,temp2=0;
    for (int i = 0;i<(*x_len);i++){
        temp1 += log(x[i]);
        temp2 += log(1-pow(x[i],a));
    }
    result += (a - 1)*temp1 + (b - 1)*temp2;
    printf("a = %f, b = %f, llhood marginal = %f\n",a,b,result);
    return result;
}

double neg_llhood_Marginal(double *x, int *x_len, double *par){
    if (fmin(par[0],par[1])<=0){
        return INFINITY;
    } else {
        return -llhood_Marginal(x, x_len, par[0], par[1]);
    }
}


double mle_marginal_optim_1(int npar, double *par, void *ex){
    RealData *ex1_marg;
    ex1_marg = ex;
    double lhood_marg=0;
    printf("Number of Marginal Parameters for each RGB = %d\n",npar);
    //printVector(ex1_marg->xvec, &ex1_marg->n);
    if (fmin(par[0],par[1])<=0){
        lhood_marg = INFINITY;
    } else {
        lhood_marg = -llhood_Marginal(ex1_marg->xvec, &ex1_marg->n, par[0], par[1]);
    }
    //lhood_marg= neg_llhood_Marginal(ex1_marg->xvec, &ex1_marg->n, par);
    //Free Memory
    //arr=NULL;
    ex1_marg=NULL;
    return lhood_marg;
}





void print_value(double value) {
    // Define thresholds for close to zero and close to one
    const double epsilon = 1e-6; // Threshold for close to zero
    const double one_threshold = 1e-6; // Threshold for close to one
    if (fabs(value) < epsilon) {
        // Value is too close to zero, use scientific notation
        printf("%e\n", value);
    } else if (value > 1.0 - one_threshold && value < 1.0 + one_threshold) {
        // Value is too close to one, use %g to avoid unnecessary precision
        printf("%0.100g\n", value);
    } else if (fabs(value - 1.0) < one_threshold) {
        // Value is too close to one, use %g to avoid unnecessary precision
        printf("%g\n", value);
    } else {
        // Use %f for normal values
        printf("%f\n", value);
    }
    return;
}


void mle_marginal_1(double *data, int len, double *res){
    //double init_par[] = {1.,1.};
    int npar = 2;
    double *init_par = create_1D_array(&npar), *final_par = create_1D_array(&npar);
    //double *init_par, *final_par;
    init_par[0]=1.;
    init_par[1]=1.;
    printf("Initial Values of marginal parameters\n");
    printVector(init_par,&npar);
    // Cited from the C-version of "Nelder-Mead Algorithm" in testmin.c file
    //const double abstol = 1e-16; // Default absolute Tolerance
    //const double reltol = 1e-8; // Default Relative Tolerance
    const double abstol = 1e-20;
    const double reltol = 1e-20;
    const double alp  = 1.0; // default  reflection factor * /
    const double bet   = 0.5; // default contraction factor * /
    const double gamma  = 2.0; // default expansion factor * /
    const int    trc    = 0;   // trace off * /
    int fail, fncnt, maxit=100000;
    double fmin;

    RealData *Y_dat1;
    Y_dat1 = malloc(sizeof(RealData));

    Y_dat1->n = len;
    //Y_dat->col = *col;
    Y_dat1->x = NULL;
    Y_dat1->xvec = data;
    Y_dat1->np = NULL;
    Y_dat1->par = NULL;
    nelder_mead_min(npar, init_par, final_par, &fmin, mle_marginal_optim, &fail, abstol, reltol, Y_dat1, alp, bet, gamma, trc, &fncnt, maxit);
    printf("fail = %d, fncnt = %d\n",fail,fncnt);
    for (int i = 0; i < (npar); i++) printf("sol[%d] = %f ",i, final_par[i]);
    printf("min value = %f\n", fmin);

    if (res){memcpy(res,final_par,(size_t)npar*sizeof(double));}
    //printf("final_par vector inside mle_marginal function\n");
    //printVector(final_par,&npar);
    //printf("res vector inside mle_marginal function\n");
    //printVector(res,&npar);
    //printf("Exiting mle_marginal function\n");

    struct timeval tv;
    gettimeofday(&tv,0);
    unsigned long newSeed = tv.tv_sec + tv.tv_usec;
    const gsl_rng_type * T;
    gsl_rng * r;
    gsl_rng_env_setup();
    T = gsl_rng_ranlxs2;
    r = gsl_rng_alloc(T);
    gsl_rng_set(r, newSeed);
    printf("generator type: %s\n", gsl_rng_name(r));
    printf("Default seed = %lu\n", gsl_rng_default_seed);
    printf("New seed value = %lu\n",newSeed);
    Y_dat1->n = len;
    //Y_dat->col = *col;
    Y_dat1->x = NULL;
    Y_dat1->xvec = data;
    Y_dat1->np = NULL;
    Y_dat1->par = NULL;
    init_par[0]=1. + gsl_rng_uniform_pos(r);
    init_par[1]=1. + gsl_rng_uniform_pos(r);
    printf("Initial Values of marginal parameters\n");
    printVector(init_par,&npar);
    final_par[0]=0.;
    final_par[1]=0.;
    nelder_mead_min(npar, init_par, final_par, &fmin, mle_marginal_optim_1, &fail, abstol, reltol, Y_dat1, alp, bet, gamma, trc, &fncnt, maxit);
    printf("fail = %d, fncnt = %d\n",fail,fncnt);
    for (int i = 0; i < (npar); i++) printf("sol[%d] = %f ",i, final_par[i]);
    printf("min value = %f\n", fmin);

    if (res){memcpy(res,final_par,(size_t)npar*sizeof(double));}


    //Free Memory
    gsl_rng_free(r);
    free_1D_array(final_par);
    free_1D_array(init_par);
    free(Y_dat1);
    Y_dat1=NULL;
    return;
}


int main(void){
    double *arr, a = 0.1,b=0.2,par[] = {a,b}, *arr_pd, *arr_den, sumlogden=0;
    int n = 100;
    arr = create_1D_array(&n);
    rMarginal(arr, n, a, b);
    printVector(arr,&n);
    printf("Negative Log-likelihood = %f\n", neg_llhood_Marginal(arr, &n, par));
    for (int i = 0;i<n;i++){
        print_value(arr[i]);        
    }
    arr_pd = create_1D_array(&n);
    pMarginal(arr, arr_pd, &n, a, b);
    printf("CDF values of Marginal Distribution\n");
    printVector(arr_pd,&n);
    arr_den = create_1D_array(&n);
    dMarginal(arr, arr_den, &n, a, b);
    printf("Density values of Marginal Distribution\n");
    printVector(arr_den,&n);
    for (int i = 0;i<n;i++){
        sumlogden += log(arr_den[i]);
    }
    printf("Negative Log-Likelihood value using sum of log|density| values = %f\n",(-1)*sumlogden);
    mle_marginal_1(arr, n, NULL);

    double **data, **rmat, alpha[] = {0.12,0.23,0.35}, beta[] = {0.8,1.24,1.67}, rho[] = {-0.7,-0.2,0.6};
    int col = 3;
    data = create_2D_array(&n,&col);
    //res = create_2D_array(&n,&col);
    rmat = create_2D_array(&col,&col);
    gen_Diag_Mat(rmat,&col,&col,1);
    rmat[0][1] = rmat[1][0] = rho[0];
    rmat[0][2] = rmat[2][0] = rho[1];
    rmat[1][2] = rmat[2][1] = rho[2];
    //rMarginalGaussianCopula(data, res, n, col, alpha, beta, rmat);
    rMarginalGaussianCopula(data, n, col, alpha, beta, rmat);
    printf("Simulated Data\n");
    printMatrix(data,&n,n,&col,0);
    //for (int i = 0;i<n;i++){
    //  for (int j = 0;j<col;j++){
    //    print_value(data[i][j]);
    // }
    // printf("\n");
    //}
    free_1D_array(arr_den);
    free_1D_array(arr_pd);
    free_2D_array(rmat,&col);
    //free_2D_array(res,&n);
    free_2D_array(data,&n);
    free_1D_array(arr);
    //printf("%f  %g  %e %f %f %f %f %g %e %f %0.10g %e %0.10f\n",1e-6,1e-6,1e-6,12e-6, 99e-6, 1.3,12e-20, 12e-20, 12e-20, 0.999999999999,              0.999999999999, 0.999999999999, 0.999999999999);
    //print_value(0.999999999999);
    //print_value(12e-20);
    return EXIT_SUCCESS;
}
