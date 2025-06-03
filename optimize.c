
/*

To compile:

gcc -c optimize.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -O3

// For Check on Memory Leaks
gcc -c optimize.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -O3 -fsanitize=address



*/



#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include "compute.h"

// ******** EM algorithm functions ********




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

printf("Probability Matrix within E-step before summation\n");
printMatrix(pmat,r,10,&g,0);
sleep(5);

    double sum;
    for (int i = 0; i < (*r); i++) {
        sum = 0.0;
        for (int j = 0; j < g; j++) {
            sum += pmat[i][j];
        }
        printf("Sum in E_step = %f\n",sum);
        for (int j = 0; j < g; j++) {
            printf("%f %f %f\n",pmat[i][j],sum,pmat[i][j]/sum);
            pmat[i][j] /= sum;
        }
   }

printf("Probability Matrix within E-step after summation and division\n");
printMatrix(pmat,r,10,&g,0);

sleep(5);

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

nelder_mead_min_v2(np, init, final, &fmin, logLikelihood_1_EM, &fail, abstol, reltol, data, alp, bet, gamma, trc, &fncnt, maxit,r,c,par[i],prob_mat,npar,i);
//logLikelihood_1_EM(int *np, double *par, double **arr, int *r, int *c, double *pars, double **prob_mat, int *npar, int g)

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





// ********** End of EM algorithm functions ********


// ********** Maximum Likelihood Estimation (MLE) Single Component function ***********


void kmeans_MLE_CM(double **data,int *row,int *col,double *par,int *npar,int *n_marg,int *n_cop){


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

 //   double *final = (double *)malloc((*npar)*sizeof(double));    
 //   if (final==NULL){
//printf("Parameter Vector (final) pointer NULL; Memory allocation error; Exit Failure\n");
//return EXIT_FAILURE;
//}    

double *par_init = (double *)malloc((*npar)*sizeof(double));  
if (par_init==NULL){    
printf("Original Initial Parameter Vector (par_init) pointer NULL; Memory allocation error; Exit Failure\n");       
return; 
}

copyVector(par, npar, 0,par_init, npar, 0);
printf("Initial Parameter Vector par\n");
printVector(par,npar);
//printf("New Initial Parameter Vector par_init\n");
//printVector(par_init,npar);

//sleep(5);
    
// Simultaneous Maximization of Both Marginal and Gaussian Copula parameters.
//nelder_mead_min_v1(npar, par, final, &fmin, logLikelihood_1, &fail, abstol, reltol, matrix, alp, bet, gamma, trc, &fncnt, maxit,row,col);
	
//	for (int i = 0; i < (*npar); i++) printf("sol[%d] = %f ",i, final[i]);

//	printf("min value = %f\n", fmin);
 
//printVector(par,npar);
//printf("Final Estimates of Parameters after Optimization\n");
//printVector(final,npar);

//printf("Log-Likelihood of Final Parameter estimates obtained using log-likelihood1 function = %f\n",logLikelihood_1(npar,final, matrix, row, col));
 
//sleep(8);

//void copyVector(double *src, int *num_src, double *dest, int *num_dest);

// Cited from Kosmidis and Karlis (2016) paper "Model-based clustering using copulas with applications"
// For getting MLEs on each partitions of data obtained from k-means algorithm, following are the 2-steps of Maximization using Nelder-Mead optimizer.

//int n_marginal = N_MARGINAL, n_copula = N_COPULA, *n_marg = &n_marginal, *n_cop = &n_copula;

double *par_marginal = (double *)malloc((*npar-(*n_cop))*sizeof(double));
if (par_marginal==NULL){     
printf("Original Initial Marginal Parameter Vector (par_marginal) pointer NULL; Memory allocation error; Exit Failure\n");
return;   
}

//void copyVector(double *src, int *num_src, int start_src, double *dest, int *num_dest, int start_dest)

copyVector(par_init, npar, 0, par_marginal, n_marg, 0);
printf("Initial Values of Marginal Parameters\n");
printVector(par_marginal, n_marg);

double *par_copula = (double *)malloc((*npar-(*n_marg))*sizeof(double));
if (par_copula==NULL){  
printf("Original Initial Copula Parameter Vector (par_copula) pointer NULL; Memory allocation error; Exit Failure\n");
return;  
} 

copyVector(par_init, npar, *npar-(*n_cop),par_copula, n_cop, 0);
printf("Initial Values of Copula Parameters\n");
printVector(par_copula, n_cop);

//copyVector(par_init,npar, 0,par,npar,0);
//printf("Resetting Values of par vector\n");
//printVector(par,npar);

double *final_marg = (double *)malloc((*n_marg)*sizeof(double));
if (final_marg==NULL){
    printf("Final Marginal Parameter Vector (final_marg) pointer is NULL; Memory allocation error; Exit Failure\n");
    return;
  }

double *final_copula = (double *)malloc((*n_cop)*sizeof(double));
if (final_copula==NULL){
    printf("Final Copula Parameter Vector (final_copula) pointer is NULL; Memory allocation error; Exit Failure\n");
    return;
  }

//sleep(5);

// Maximization Step-1 for Marginal Parameters:

//fmin=0.0;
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
//printf("Initial Values of Marginal Parameters after Parameter Transformation\n");
//printVector(par_marginal, n_marg);

nelder_mead_min_v3(n_marg, par_marginal, final_marg, &fmin, logLikelihood_marg, &fail, abstol, reltol, data,alp, bet, gamma, trc, &fncnt, maxit,row,col,npar,par);

for (int i = 0; i < (*n_marg); i++) printf("sol[%d] = %f ",i, final_marg[i]);
 printf("min value = %f\n", fmin);
 
 //printf("Optimized Final Values of Marginal Parameters after Parameter Transformation\n");
//printVector(final_marg, n_marg);
 
printf("Initial Values of par vector\n");
 printVector(par,npar);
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
copyVector(final_marg,n_marg, 0,par,npar,0);
printf("Final Values of par vector after Maximization of Marginal Parameters Step-1\n");
printVector(par,npar);

// Maximization Step-2: for Copula Parameters:

//sleep(5);

//fmin=0.0;
/*
for (int i = 0;i<(*n_cop);i++){
	par_copula[i] = tanh(par_copula[i]);
	}
*/
//printf("Initial Values of Copula Parameters after Parameter Transformation.\n");
//printVector(par_copula, n_cop);

 nelder_mead_min_v3(n_cop, par_copula, final_copula, &fmin, logLikelihood_cop, &fail, abstol, reltol, data,alp, bet, gamma, trc, &fncnt, maxit,row,col,npar,par);

for (int i = 0; i < (*n_cop); i++) printf("sol[%d] = %f ",i, final_copula[i]);   
printf("min value = %f\n", fmin);

//printf("Optimized Final Values of Copula Parameters after Parameter Transformation\n");
//printVector(final_copula, n_cop);
    
printf("Prior Values of par vector\n");     
printVector(par,npar);
/*
for (int i = 0;i<(*n_cop);i++){
	final_copula[i] = atanh(final_copula[i]);
	}
  */
copyVector(final_copula,n_cop, 0,par,npar,*npar - *n_cop);   
printf("Final Values of par vector after Maximization of Copula Parameters Step-2\n");    
printVector(par,npar);

//sleep(5);

// Finally after Maximization of Marginal and Copula Parameters.

printf("Initial Parameter Vector before MLE estimation\n");                                                                               
printVector(par_init,npar);
printf("Final Parameter Vector after MLE estimation\n");
printVector(par,npar);

//printf("Simultaneous Log-Likelihood of Final Parameter estimates obtained using log-likelihood_1 function = %f\n",logLikelihood_1(npar,final, matrix, row, col));

printf(" Log-Likelihood of Two-Step Estimation of Final Parameter estimates obtained using log-likelihood_1 function = %f\n",logLikelihood_1(npar,par, data, row, col));


// Free Memory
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
    
return;
}

// ********** End of Maximum Likelihood Estimation (MLE) Single Component function ***********

