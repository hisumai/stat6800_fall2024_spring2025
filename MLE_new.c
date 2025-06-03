/*
 * Code to compute the Joint MLE of parameters of Gaussian Copula with Kumaraswamy distribution for a given data.
 *
 * // To create executable file.
 * gcc -o MLE_new MLE_new.c data_IO.o marginal.o compute.o nelder_mead_min_v0.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 * OR
 * gcc -o MLE_new MLE_new.c data_IO.o marginal.o compute.o nelder_mead_min.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 *
 *
 * // To compile to a (.o) object file.
 * gcc -c MLE_new.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 *
 * // To create debugging symbols for gnu or valgrind
 * gcc -o MLE_new MLE_new.c data_IO.o marginal.o compute.o nelder_mead_min_v0.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g
 *
 * // To use -fsanitize=address flag
 * gcc -o MLE_new MLE_new.c data_IO.o marginal.o compute.o nelder_mead_min_v0.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -fsanitize=address -fno-omit-frame-pointer
 *
 * // To use valgrind
 * valgrind --tool=memcheck --leak-check=yes --show-reachable=yes --num-callers=20  --track-fds=yes --track-origins=yes -v ./MLE_new -d <Data File>
 * 
 * // To run program
 * ./MLE_new -d <Data File>
 *
 *
 */








#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include "marginal.h"
#include "compute.h"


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

// ** Some Function Declarations **

double neg_lhood_marginal_copula(double *par, int *npar, int r, int c, double **data);

// *** End of Some Function Declarations ***



void pMarginal_n(double *q, double *res, int *q_len, double a, double b){
    for (int i = 0;i<(*q_len);i++){
        res[i] = 1 - pow((1 - pow(q[i],a)),b);
    }
    return;
}

double det_corrMat(double *par, int *npar){
    if (*npar!=3){
        fprintf(stderr,"Correlation Matrix should be of dimensions 3x3 for this case.\n");
        return EXIT_FAILURE;
    } else {
        double det=0, rho12 = par[0], rho13 = par[1], rho23 = par[2];
        det = (1-pow(rho23,2)) + rho12*(rho23*rho13-rho12) + rho13*(rho12*rho23 - rho13);
        return det;
    }
}

void inv_corrMat(double **res, int r, int c, double *par, int *npar){
    if (*npar!=3){
        fprintf(stderr,"Correlation Matrix should be of dimensions 3x3 for this case.\n");
        return;
    }
    double det = det_corrMat(par,npar), rho12 = par[0], rho13 = par[1], rho23 = par[2];
    res[0][0] = 1 - pow(rho23,2);
    res[0][1] = (-1)*(rho12 - rho13*rho23);
    res[0][2] = rho12*rho23 - rho13;
    res[1][0] = (-1)*(rho12 - rho23*rho13);
    res[1][1] = 1 - pow(rho13,2);
    res[1][2] = (-1)*(rho23 - rho13*rho12);
    res[2][0] = rho12*rho23 - rho13;
    res[2][1] = (-1)*(rho23 - rho12*rho13);
    res[2][2] = 1 - pow(rho12,2);
    double **imat = create_2D_array(&r,&c);
    gen_Diag_Mat(imat,&r,&c,1);
    for (int i = 0; i <(r); i++){
        for (int j = 0; j <(c); j++){
            res[i][j] /= (det);
            res[i][j] -= imat[i][j];
        }
    }
    free_2D_array(imat,&r);
    return;
}

double lhood_marginal_copula(double **data, int r, int c, double *alpha, double *beta, double *rho){
    double lhood=0,det =  det_corrMat(rho,&c), **res_mat = create_2D_array(&c, &c), **res_data=create_2D_array(&r,&c);
    inv_corrMat(res_mat, c, c, rho, &c);
    kumaraCdfMatrix_MLE(data, &r, &c,res_data, alpha, c, beta,c);
    norm_Inv_Matrix_MLE(&r, &c,res_data);
    double marg_ln=0,sum_gauss_kernel=0,*gauss_kernel=create_1D_array(&r);
    ln_Marginal(data,&r,&c,alpha, beta, &marg_ln);
    gauss_kernel_1(res_data, &r, &c, res_mat,gauss_kernel);
    for (int i = 0;i<r;i++){
        sum_gauss_kernel += gauss_kernel[i];
    }
    lhood = (-r*log(fabs(det)))/2 - sum_gauss_kernel/2 + marg_ln;

    //Free Memory
    free_1D_array(gauss_kernel);
    free_2D_array(res_mat,&c);
    free_2D_array(res_data,&r);

    return lhood;
}

double min_vec(double *vec, int *size){
    double min = vec[0];
    for (int i = 1;i<(*size);i++){
        if (vec[i]<min){
            min = vec[i];
        }
    }
    return min;
}

double max_vec(double *vec, int *size){
    double max = vec[0];
    for (int i = 1;i<(*size);i++){
        if (vec[i]>max){
            max = vec[i];
        }
    }
    return max;
}




int chk_constraint(double *a, double *b, double *rho, int npar){
    double min = 0, max = 0, det = det_corrMat(rho, &npar);
    int tmpSize1 = 4, tmpSize2 = 3;
    double *a_tmp = create_1D_array(&npar), *b_tmp = create_1D_array(&npar), *rho_tmp = create_1D_array(&npar),*tmp1 = create_1D_array(&tmpSize1), *tmp2 = create_1D_array(&tmpSize2);
    memcpy(a_tmp,a, (size_t)npar*sizeof(double));
    memcpy(b_tmp,b, (size_t)npar*sizeof(double));
    memcpy(rho_tmp,rho, (size_t)npar*sizeof(double));
    for (int i = 0;i<npar;i++){
        a_tmp[i] -= 0.01;
        b_tmp[i] -= 0.01;
        rho_tmp[i] = fabs(rho_tmp[i]);
    }
    tmp1[0] = min_vec(a_tmp,&npar);
    tmp1[1] = min_vec(b_tmp,&npar);
    tmp1[2] = min_vec(rho_tmp,&npar);
    tmp1[3] = det - 1e-5;
    memcpy(a_tmp,a, (size_t)npar*sizeof(double));
    memcpy(b_tmp,b, (size_t)npar*sizeof(double));
    for (int i = 0;i<npar;i++){
        a_tmp[i] /= 10;
        b_tmp[i] /= 10;
    }
    tmp2[0] = min_vec(a_tmp,&npar);
    tmp2[1] = min_vec(b_tmp,&npar);
    tmp2[2] = min_vec(rho_tmp,&npar);
    min = min_vec(tmp1,&tmpSize1);
    max = max_vec(tmp2, &tmpSize2);
    int result = -1;
    if (min < 0 || max>=0.95){
        result = 1;
    } else {
        result = 0;
    }
    // Free Memory
    free_1D_array(a_tmp);
    free_1D_array(b_tmp);
    free_1D_array(rho_tmp);
    free_1D_array(tmp1);
    free_1D_array(tmp2);

    return result;
}

double neg_lhood_marginal_copula_optim(int npar, double *par, void *ex){
    //RealData *ex1 = (RealData *)ex;
    RealData *ex1;
    ex1 = ex;
    //int r = ex1->n, c = ex1->col;
    //double **data = ex1->x, lhood = 0;
    //lhood = neg_lhood_marginal_copula(par, &npar, r, c, data);
    double lhood = 0;
    lhood = neg_lhood_marginal_copula(par, &npar, ex1->n, ex1->col, ex1->x);
    //Free Memory
    //data=NULL;
    ex1=NULL;
    return lhood;
}

double neg_lhood_marginal_copula(double *par, int *npar, int r, int c, double **data){
    double neg_lhood = 0, *a = create_1D_array(&c), *b = create_1D_array(&c), *rho = create_1D_array(&c);
    for (int i = 0;i<(*npar);i++){
        if (i<3){
            a[i] = par[i];
        } else if (i<6){
            b[i-3] = par[i];
        } else {
            rho[i-6] = par[i];
        }
    }
    if (chk_constraint(a,b,rho,3)){
        neg_lhood = INFINITY;
    } else {
        neg_lhood = -lhood_marginal_copula(data, r, c, a, b, rho);
    }

    //free memory
    free_1D_array(a);
    free_1D_array(b);
    free_1D_array(rho);
    return neg_lhood;
}

double mle_marginal_optim(int npar, double *par, void *ex){
    //RealData *ex1 = (RealData *)ex;
    RealData *ex1_marg;
    ex1_marg = ex;
    //int len = ex1->n;
    //double *arr=ex1->xvec, lhood_marg = 0;
    double lhood_marg=0;
    printf("Number of Marginal Parameters for each RGB = %d\n",npar);
    //printVector(ex1_marg->xvec, &ex1_marg->n);
    lhood_marg= neg_llhood_Marginal(ex1_marg->xvec, &ex1_marg->n, par);
    //Free Memory
    //arr=NULL;
    ex1_marg=NULL;
    return lhood_marg;
}

void mle_marginal(double *data, int len, double *res){
    //double init_par[] = {1.,1.};
    int npar = 2;
    double *init_par = create_1D_array(&npar), *final_par = create_1D_array(&npar);
    //double *init_par, *final_par;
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


    init_par[0]=1.+ gsl_rng_uniform_pos(r);
    init_par[1]=1.+ gsl_rng_uniform_pos(r);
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

    //double mle_marginal_optim_1(int npar, double *par, void *ex)

    nelder_mead_min(npar, init_par, final_par, &fmin, mle_marginal_optim_1, &fail, abstol, reltol, Y_dat1, alp, bet, gamma, trc, &fncnt, maxit);
    printf("fail = %d, fncnt = %d\n",fail,fncnt);
    for (int i = 0; i < (npar); i++) printf("sol[%d] = %f ",i, final_par[i]);
    printf("min value = %f\n", fmin);

    memcpy(res,final_par,(size_t)npar*sizeof(double));
    //printf("final_par vector inside mle_marginal function\n");
    //printVector(final_par,&npar);
    //printf("res vector inside mle_marginal function\n");
    //printVector(res,&npar);
    //printf("Exiting mle_marginal function\n");

    //Free Memory
    gsl_rng_free(r);
    free_1D_array(final_par);
    free_1D_array(init_par);
    free(Y_dat1);
    Y_dat1=NULL;
    return;
}

double mean(double *vec, int *size){
    double sum = 0;
    for (int i = 0;i<(*size);i++){
        //printf("vec[%d] = %f\n",i,vec[i]);
        sum += vec[i];
    }
    //printf("sum = %f, size = %d, mean = %f\n",sum,*size,sum/(*size));
    return (sum/(*size));
}

double var_sum(double *vec, int *size, double mean){
    double sum = 0;
    for (int i = 0;i<(*size);i++){
        sum += pow(vec[i]-(mean),2);
    }
    return sum;
}

double cov_sum(double *vec1, int *size1, double *vec2, int *size2, double mean1, double mean2){
    if ((*size1)!=(*size2)){
        fprintf(stderr,"Vectors Must be of Same Length for Computing Covariance Sum\n");
        return NAN;
    } else {
        double sum = 0;
        for (int i = 0;i<(*size1);i++){
            sum += ((vec1[i]-(mean1))*(vec2[i]-(mean2)));
        }
        return sum;
    }
}

double cor(double *vec1, int *size1, double *vec2, int *size2){
    double cor = 0, mean1 = mean(vec1, size1), mean2 = mean(vec2, size2), varsum1 = var_sum(vec1, size1, mean1), varsum2 = var_sum(vec2, size2, mean2), covSum = cov_sum(vec1, size1, vec2, size2, mean1, mean2);
    cor = covSum/sqrt(varsum1*varsum2);
    return cor;
}



void findMLE(double **data, int r, int c, int *npam){
    //int n_total_par = 9;
    int n_total_par = *npam;
    double *par_init = create_1D_array(&n_total_par);
    fill_1D_array(par_init, &n_total_par, 0.1);
    int n_marg_init_par = 2;
    double *tmp_init = create_1D_array(&n_marg_init_par);
    double *data_col = create_1D_array(&r);
    //extract_col(data, r, c, data_col, r, 0);
    //mle_marginal(data_col, r, tmp_init);
    for (int i = 0;i<c;i++){
        extract_col(data, r, c, data_col, r, i);
        //printVector(data_col,&r);
        mle_marginal(data_col, r, tmp_init);
        //printVector(tmp_init, &n_marg_init_par);
        par_init[i] = tmp_init[0];
        par_init[3+i] = tmp_init[1];
    }
    printVector(par_init,&n_total_par);
    double **res = create_2D_array(&r,&c);
    //for (int i = 0;i<c;i++){
    kumaraCdfMatrix_MLE(data, &r, &c,res, par_init, c, par_init+c,c);
    norm_Inv_Matrix_MLE(&r, &c,res);
    //}
    //printVector(par_init,&n_total_par);
    double *data_col_1 = create_1D_array(&r),temp=0;
    int count = -1;
    //printMatrix(res,&r,10,&c,0);
    for (int i = 0;i<(c-1);i++){
        extract_col(res, r, c, data_col, r, i);
        for (int j = i+1;j<c;j++){
            //extract_col(res, r, c, data_col, r, i);
            extract_col(res, r, c, data_col_1, r, j);
            //temp = gsl_stats_correlation(data_col, 1, data_col_1, 1, (size_t)r);
            temp = cor(data_col,&r,data_col_1,&r);
            //printf("Mean of Data column = %d is %f and Mean of Data column = %d is %f\n",i,mean(data_col, &r),j,mean(data_col_1, &r));
            //printf("Variance Sum of Data column = %d is %f and Variance Sum of Data column = %d is %f\n",i,var_sum(data_col, &r, mean(data_col, &r)),j,var_sum(data_col_1, &r, (mean(data_col_1,&r))));
            //printf("Correlation between Data column = %d and Data column = %d is %f\n",i,j,temp);
            //par_init[6+(++count)] = gsl_stats_correlation(data_col, 1, data_col_1, 1, (size_t)r);
            par_init[6+(++count)] = temp;
        }
    }
    //printVector(par_init,&n_total_par);
    printf("Initial Parameters for Optimization\n");
    printVector(par_init,&n_total_par);

    // Cited from the C-version of "Nelder-Mead Algorithm" in testmin.c file
    const double abstol = 1e-20;
    const double reltol = 1e-20;
    const double alp  = 1.0; // default  reflection factor * /
    const double bet   = 0.5; // default contraction factor * /
    const double gamma  = 2.0; // default expansion factor * /
    const int    trc    = 0;   // trace off * /
    int fail, fncnt, maxit=100000;
    double fmin;

    RealData *Y_dat;
    Y_dat = malloc(sizeof(RealData));
    double *par_final = create_1D_array(&n_total_par);

    Y_dat->n = r;
    Y_dat->col = c;
    Y_dat->x = data;
    Y_dat->xvec = NULL;
    Y_dat->np = NULL;
    Y_dat->par = NULL;

    nelder_mead_min(n_total_par, par_init, par_final, &fmin, neg_lhood_marginal_copula_optim, &fail, abstol, reltol, Y_dat, alp, bet, gamma, trc, &fncnt, maxit);

    for (int i = 0; i < (n_total_par); i++) printf("sol[%d] = %f ",i, par_final[i]);
    printf("min value = %f\n", fmin);

    printf("Final MLE estimates of Parameters after Optimization\n");
    printVector(par_final,&n_total_par);

    //Free Memory
    free_1D_array(par_final);
    free(Y_dat);
    Y_dat=NULL;
    free_1D_array(data_col_1);
    free_2D_array(res, &r);
    free_1D_array(tmp_init);
    free_1D_array(data_col);
    free_1D_array(par_init);

    return;
}

// Main Function
int main(int argc, char *argv[]){
    if (argc != 3) {
        fprintf(stderr, "Usage: %s -d <Data File>\n", argv[0]);
        return EXIT_FAILURE;
    }

    char *data_file = NULL;

    for (int i = 0; i < (argc); i++) {
        if (strcmp(argv[i], "-d") == 0) {
            if ((i+1)<argc){data_file = argv[i + 1];}
        } 
    }
    if (data_file) {
        int row_data = 0,col_data = 0, n_pam = NPAM;
        checkDim_file(data_file, &row_data, &col_data);
        printf("Dimensions of Input Data File: Rows = %d, Columns = %d\n",row_data,col_data);
        if (col_data != P){
            fprintf(stderr, "Wrong Data_File <%s> argument provided.\n",data_file);
            return EXIT_FAILURE;
        }
        double **data;
        data = create_2D_array(&row_data, &col_data);
        createMatrix_file(data_file,data,&row_data,&col_data);
        //createMatrix(data_file,data);
        printf("First few rows of Data\n");
        printMatrix(data,&row_data,10,&col_data,0);
        printf("Last few rows of data\n");
        printMatrix(data,&row_data,10,&col_data,1);

        // Call MLE function
        findMLE(data, row_data, col_data, &n_pam);

        // Free Memory
        free_2D_array(data,&row_data);


    } else {
        fprintf(stderr, "Invalid arguments provided.\n");
        return EXIT_FAILURE;
    }

    //Free Memory
    data_file=NULL;



    return EXIT_SUCCESS;
}

