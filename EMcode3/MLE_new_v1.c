/*
 * Code to compute the Joint MLE of parameters of Gaussian Copula with Kumaraswamy distribution for a given data.
 * // Excludes Main Function.
 *
 *
 * // To compile to a (.o) object file.
 * gcc -o MLE_new_v1.o -c MLE_new_v1.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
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
 * 
 *
 *
 */








#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
//#include "marginal.h"
#include "compute.h"
#include "nelder_mead_min_MLE3D.h"
#include "nelder_mead_new.h"

// **** Structure Definition ***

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


// ****** End of Structure Definition ******

// ** Some Function Declarations **

//double neg_lhood_marginal_copula(double *par, int *npar, int r, int c, double **data);

// *** End of Some Function Declarations ***

int sign(double x){
	return (x==0)?0:(x>0?1:-1);
}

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
	//printf("log-likelihood = %f\n",lhood);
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
	if (fmin(varsum1,varsum2)==0 && fmax(varsum1,varsum2)==0)
		cor = 1;
	else if (fmin(varsum1,varsum2)==0 && fmax(varsum1,varsum2)>0)
		cor = 0;
	else 
		cor = covSum/sqrt(varsum1*varsum2);
	//printf("mean1 = %f, mean2 = %f, varsum1 = %f, varsum2 = %f, covSum = %f, cor = %f\n",mean1,mean2,varsum1, varsum2,covSum, cor);
	return cor;
}

// Constraints updated on June 27, 2025
int chk_constraint(double *a, double *b, double *rho, int npar){

	double min = 0, min_marg=0, max_rho=0, det = det_corrMat(rho, &npar);//max_marg = 0
	int tmpSize1 = 4, tmpSize2 = 6; //tmpSize2 = 2 or 3; //tmpSize1 = 10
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
	min = min_vec(tmp1,&tmpSize1);

	/*
	   for (int i = 0;i<tmpSize1;i++){
	   if (i<3){
	   tmp1[i] = a_tmp[i];
	   } else if (i<6){
	   tmp1[i] = b_tmp[i];
	   } else if (i<9){
	   tmp1[i] = rho_tmp[i];
	   } else {
	   tmp1[i] = det - 1e-5;
	   }			
	   }*/    

	memcpy(a_tmp,a, (size_t)npar*sizeof(double));
	memcpy(b_tmp,b, (size_t)npar*sizeof(double));

	for (int i = 0;i<npar;i++){
		a_tmp[i] /= 10;
		b_tmp[i] /= 10;
		tmp2[i] = a_tmp[i];
		tmp2[3+i] = b_tmp[i];
	}
	//tmp2[0] = max_vec(a_tmp,&npar); //min_vec(a_tmp,&npar);
	//tmp2[1] = max_vec(b_tmp,&npar); // min_vec(b_tmp,&npar);
	//tmp2[2] = min_vec(rho_tmp,&npar);

	min_marg = min_vec(tmp2,&tmpSize2);
	//max_marg = max_vec(tmp2, &tmpSize2);
	max_rho = max_vec(rho_tmp,&npar);

	int result = -1;
	// if (min < 0 || max>=0.95){
	//	if (min<=0 || min_vec(a,&npar)<1 || max_vec(a,&npar)>100 ||min_vec(b,&npar)<1 || max_vec(b,&npar)>100 || min_marg<0.1 || max_marg>10 || max_rho>=0.95){

	//if (min<=0 || min_marg<0.1 || max_marg>10 || max_rho>=0.95){

	//if (min < 0 || max_marg<1 || max_rho>=0.95){	
	//printVector(tmp1,&tmpSize1);
	//printVector(tmp2,&tmpSize2);
	//printf("min = %f, max_marg = %f, max_rho = %f\n",min,max_marg,max_rho);

	//if (min<=0 || max_rho>0.95 || min_marg<0.1 || max_vec(a_tmp,&npar)>0.5 || max_marg>1){
	//if (min<=0 || min_marg<0.1 || max_vec(a_tmp,&npar)>0.5 || max_vec(b_tmp,&npar)>1 || max_rho>0.95){
	//if (min<=0 || max_rho>0.95 || min_marg<0.1 || max_vec(a_tmp,&npar)>0.5 || max_marg>0.6){
	if (min<=0 || max_rho>0.95 || min_marg<0.1 || max_vec(a_tmp,&npar)>0.5 || max_vec(b_tmp,&npar)>0.6){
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
	//printf("Result of Constraint = %d\n",result);
	return result;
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
	printf("check Constraint = %d\n",chk_constraint(a,b,rho,3));
	if (chk_constraint(a,b,rho,3)){			
		neg_lhood = INFINITY;
	} else {
		neg_lhood = -lhood_marginal_copula(data, r, c, a, b, rho);
		//neg_lhood = lhood_marginal_copula(data, r, c, a, b, rho);
	}
	//printf("neg_lhood = %f\n",neg_lhood);
	//free memory
	free_1D_array(a);
	free_1D_array(b);
	free_1D_array(rho);
	printf("neg_lhood = %f\n",neg_lhood);
	return neg_lhood;
}

// New version of Joint Marginal and Copula log-likelihood function called by optimizer (Updated on June 27, 2025)
double neg_lhood_marginal_copula_optim(int npar, double *par, void *ex){

	RealData *ex1 = (RealData *)ex;

	int r = ex1->n, c = ex1->col;
	double **data = ex1->x, lhood = 0,*alpha = create_1D_array(&c), *beta = create_1D_array(&c), *rho = create_1D_array(&c);

	for (int i = 0;i<(npar);i++){
		if (i<3){
			alpha[i] = par[i];
		} else if (i<6){
			beta[i-3] = par[i];
		} else {
			rho[i-6] = par[i];
		}
	}

	//if (chk_constraint(alpha,beta,rho,3)){
	if (((fmin(alpha[0],beta[0])<1e-5 || fabs(rho[0])>0.99) || (fmin(alpha[1],beta[1])<1e-5 || fabs(rho[1])>0.99) || (fmin(alpha[2],beta[2])<1e-5 || fabs(rho[2])>0.99))){
		lhood = INFINITY;
	} 
	if (isfinite(lhood)){
		if (det_corrMat(rho,&c)<1e-5){
			lhood = INFINITY;
		}
		else {
			double det =  det_corrMat(rho,&c);
			if (det<=0) {
				lhood = -INFINITY;
			} else {
				double **res_mat = create_2D_array(&c, &c), **res_data=create_2D_array(&r,&c),marg_ln=0,sum_gauss_kernel=0,*gauss_kernel=create_1D_array(&r);
				inv_corrMat(res_mat, c, c, rho, &c);
				kumaraCdfMatrix_MLE(data, &r, &c,res_data, alpha, c, beta,c);
				norm_Inv_Matrix_MLE(&r, &c,res_data); 
				ln_Marginal(data,&r,&c,alpha, beta, &marg_ln);
				gauss_kernel_1(res_data, &r, &c, res_mat,gauss_kernel);
				for (int i = 0;i<r;i++){
					sum_gauss_kernel += gauss_kernel[i];
				}
				//lhood = -((-r*log(fabs(det)))/2 - sum_gauss_kernel/2 + marg_ln);
				lhood = -((-r*log(det))/2 - sum_gauss_kernel/2 + marg_ln);

				//Free Memory from else scope
				free_1D_array(gauss_kernel);
				free_2D_array(res_mat,&c);
				free_2D_array(res_data,&r);
			}


		}
	}

	//Free Memory
	data=NULL;
	free_1D_array(alpha);
	free_1D_array(beta);
	free_1D_array(rho);
	ex1=NULL;
	return lhood;

	//RealData *ex1 = (RealData *)ex;
	//RealData *ex1;
	//ex1 = ex;
	//int r = ex1->n, c
	//= ex1->col;
	//double **data = ex1->x, lhood = 0;
	//lhood = neg_lhood_marginal_copula(par, &npar, r, c, data);
	//double lhood = 0;
	//lhood = neg_lhood_marginal_copula(par, &npar, ex1->n, ex1->col, ex1->x);
	//Free Memory
	//data=NULL;
	//ex1=NULL;
	//return lhood;
}



// New version of Marginal log-likelihood function called by optimizer (Updated on June 27, 2025)
double mle_marginal_optim(int npar, double *par, void *ex){
	if (npar!=2){
		fprintf(stderr,"Wrong Number of Marginal Parameters : %d; Correct Number of Marginal parameters = 2.\n",npar);
		return EXIT_FAILURE;
	} else {
		RealData *ex1_marg = (RealData *)ex;

		//RealData *ex1_marg;ex1_marg = ex;

		int len = ex1_marg->n;
		double *arr=ex1_marg->xvec, lhood_marg = 0,a = par[0], b = par[1];

		//double lhood_marg=0;
		//printf("Number of Marginal Parameters for each RGB = %d\n",npar);
		//printVector(ex1_marg->xvec, &ex1_marg->n);
		//lhood_marg= neg_llhood_Marginal(ex1_marg->xvec, &ex1_marg->n, par);

		//if ((par[0]<=0 || par[1]<=0) || (par[0]<1 || par[1]<1) || (par[0]>100 || par[1]>100)){
		//if ((a<1 || b<1) || (a>100 || b>100)){
		//if ((a<1 || b<1) || (a>5 || b>10)){
		//if ((a<1 || b<1) || (a>5 || b>6)){
		if (a<1e-5 || b<1e-5){	
			lhood_marg = INFINITY;
		} else {

			//  printf("mle_marginal_optim_1: If FALSE part: par[0] = %f , par[1] = %f\n",par[0],par[1]);
			//lhood_marg = -llhood_Marginal(ex1_marg->xvec, &ex1_marg->n, par[0], par[1]);
			//lhood_marg = llhood_Marginal(ex1_marg->xvec, &ex1_marg->n, par[0], par[1]);
			// printf("After optimization, from If else part of mle_marginal_optim_1: par[0] = %f , par[1] = %f\n",par[0],par[1]);

			if ((a<=0) | (b<=0)){
				return 1/0.;
			} else {

				double temp1=0,temp2=0;
				//lhood_marg = (len)*(log(a) + log(b));
				lhood_marg -= (len)*(log(a) + log(b));
				for (int i = 0;i<(len);i++){
					temp1 += log(arr[i]);
					temp2 += log(1-pow(arr[i],a));
				}
				//lhood_marg += ((a - 1)*temp1 + (b - 1)*temp2);
				lhood_marg -= ((a - 1)*temp1 + (b - 1)*temp2);

				//printf("a = %f, b = %f, llhood marginal = %f\n",a,b,result);
				//return result;
				//lhood_marg = -lhood_marg;
			}
		}	

		//Free Memory
		arr=NULL;
		ex1_marg=NULL;
		return lhood_marg;
	}



	//RealData *ex1 = (RealData *)ex;
	//RealData *ex1_marg;
	//ex1_marg = ex;
	//int len = ex1->n;
	//double *arr=ex1->xvec, lhood_marg = 0;
	//double lhood_marg=0;
	//printf("Number of Marginal Parameters for each RGB = %d\n",npar);
	//printVector(ex1_marg->xvec, &ex1_marg->n);
	//lhood_marg= neg_llhood_Marginal(ex1_marg->xvec, &ex1_marg->n, par);
	//Free Memory
	//arr=NULL;
	//ex1_marg=NULL;
	//return lhood_marg;
	}

	void mle_marginal(double *data, int len, double *res){
		//double init_par[] = {1.,1.};
		int npar = 2;
		double *init_par = create_1D_array(&npar), *final_par = create_1D_array(&npar);

		//double *init_par, *final_par;
		/*    struct timeval tv;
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
		      printf("New seed value = %lu\n",newSeed);*/


		//    init_par[0]=1.+ gsl_rng_uniform_pos(r);
		//  init_par[1]=1.+ gsl_rng_uniform_pos(r);

		init_par[0]=1.;
		init_par[1]=1.;
		printf("Initial Values of marginal parameters\n");
		printVector(init_par,&npar);

		// Cited from the C-version of "Nelder-Mead Algorithm" in testmin.c file
		//const double abstol = 1e-16; // Default absolute Tolerance
		//const double reltol = 1e-8; // Default Relative Tolerance
		const double abstol = -INFINITY; // -1e30 Change Absolute Tolerance Value for Negative-valued functions.Previous value was 1e-20. Can be set at -INFINITY also.
		const double reltol = 1e-20;
		const double alp  = 1.0; // default  reflection factor * /
		const double bet   = 0.5; // default contraction factor * /
		const double gamma  = 2.0; // default expansion factor * /
		const int    trc    = 0;   // trace off(0) or on(1) * /
		int fail, fncnt, maxit=10000;
		double fmin;

		RealData *Y_dat1;
		Y_dat1 = malloc(sizeof(RealData));

		Y_dat1->n = len;
		Y_dat1->xvec = data;


		//double mle_marginal_optim_1(int npar, double *par, void *ex)

		//nelder_mead_min(npar, init_par, final_par, &fmin, mle_marginal_optim, &fail, abstol, reltol, Y_dat1, alp, bet, gamma, trc, &fncnt, maxit);

		nelder_mead_min_1(npar, init_par, final_par, &fmin, mle_marginal_optim, &fail, abstol, reltol, Y_dat1, alp, bet, gamma, trc, &fncnt, maxit);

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
		//gsl_rng_free(r);
		free_1D_array(final_par);
		free_1D_array(init_par);
		free(Y_dat1);
		Y_dat1=NULL;
		return;
	}


	void mle_marginal_new1(double *data, int len, double *res){

		int npar = 2;
		double *init_par = create_1D_array(&npar); // *final_par = create_1D_array(&npar);

		init_par[0]=1.;
		init_par[1]=1.;
		printf("Initial Values of marginal parameters\n");
		printVector(init_par,&npar);

		// Cited from the Newer C-version of "Nelder-Mead Algorithm" in testminstat_new.c file
		const double reltol = 1e-8; // Default value = 1e-20; New value = 1e-6 or 1e-8
		const double h = 1;
		int fail, maxit=10000; //Previous/Default Iteration:10000
		double fmin;

		RealData *Y_dat1;
		Y_dat1 = malloc(sizeof(RealData));

		Y_dat1->n = len;
		Y_dat1->xvec = data;


		fail = nelder_mead(mle_marginal_optim, npar, &fmin, init_par, Y_dat1, h, reltol, maxit);

		printf("Function Count  = %d\n",fail);
		//if (fail>=maxit){printf("Convergence Failed\n");}
		if (fail>maxit){printf("Convergence Failed\n");}
		for (int i = 0; i < (npar); i++) printf("sol[%d] = %f ",i, init_par[i]);
		printf("min value = %f\n", fmin);

		memcpy(res,init_par,(size_t)npar*sizeof(double));


		//Free Memory
		//free_1D_array(final_par);
		free_1D_array(init_par);
		free(Y_dat1);
		Y_dat1=NULL;
		return;
	}


	double marginal_func(const gsl_vector *v, void *params){

		double par[2];
		par[0] = gsl_vector_get(v,0);
		par[1] = gsl_vector_get(v,1);

		return mle_marginal_optim((int)(sizeof(par)/sizeof(par[0])), par, params);

		//return ((gsl_vector_get(v,0)<=0 || gsl_vector_get(v,1)<=0) || (gsl_vector_get(v,0)<1 || gsl_vector_get(v,1)<1) || (gsl_vector_get(v,0)>100 || gsl_vector_get(v,1)>100))?(INFINITY):(-(llhood_Marginal(((RealData *)params)->xvec, &((RealData *)params)->n, gsl_vector_get(v, 0), gsl_vector_get(v, 1))));

		//    return (gsl_vector_get(v,0)<=0 || gsl_vector_get(v,1)<=0)?(INFINITY):(-(llhood_Marginal(((RealData *)params)->xvec, &((RealData *)params)->n, gsl_vector_get(v, 0), gsl_vector_get(v, 1))));
	}


	int gsl_marginal_func(double *data,int len, double *res){
		printf("Inside Marginal Log-likelihood function\n");
		RealData *par;
		par = malloc(sizeof(RealData));
		par -> n = len;
		par -> xvec = data;
		const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex2;
		gsl_multimin_fminimizer *s = NULL;
		gsl_vector *ss, *x;
		gsl_multimin_function minex_func;

		size_t iter = 0;
		int status;
		double size=0;

		// * Starting point * 
		x = gsl_vector_alloc (2);
		gsl_vector_set (x, 0, 1.0);
		gsl_vector_set (x, 1, 1.0);

		// * Set initial step sizes to 1 *
		ss = gsl_vector_alloc (2);
		gsl_vector_set_all (ss, 1.0);

		// * Initialize method and iterate *
		minex_func.n = 2;
		minex_func.f = marginal_func;
		minex_func.params = (void *)par;

		s = gsl_multimin_fminimizer_alloc(T, 2);
		gsl_multimin_fminimizer_set(s, &minex_func, x, ss);

		do
		{
			iter++;
			status = gsl_multimin_fminimizer_iterate(s);
			//    printf("status gsl_multimin_fminimizer_iterate = %d\n",status);
			if (status){
				break;
			}

			size = gsl_multimin_fminimizer_size(s);
			//  printf("size = %g\n",size);

			status = gsl_multimin_test_size(size, 1e-14);// 1e-20 Previous/Default abs tolerance; New abs tolerance based on data; 1e-14 on snedecorMural Image data
			//  printf("status gsl_multimin_test_size = %d\n",status);

			if (status == GSL_SUCCESS)
			{
				//printf ("converged to minimum at\n");
				// printf ("converged to minimum at %ld %f %f f() = %f size = %g\n",iter,gsl_vector_get(s->x, 0),gsl_vector_get(s->x, 1), s->fval, size);
				break;
			}
			//   printf ("Iteration = %ld, Minimum Function value = %f, step size = %g, and following MLE\n",iter, s->fval, size);
			//   gsl_vector_fprintf(stdout, s->x, "%f");

		}
		while (status == GSL_CONTINUE && iter < 10000);

		// printf("Final Marginal MLE Results\n");

		printf ("Converged to minimum at Iteration=%ld, alpha_MLE=%f, beta_MLE=%f,Minimum log-likelihood value= %f, and size = %g\n",iter,gsl_vector_get (s->x, 0),gsl_vector_get (s->x, 1),s->fval,size);

		if (res){res[0] = gsl_vector_get (s->x, 0); res[1] = gsl_vector_get (s->x, 1);}

		// Free Memory
		gsl_vector_free(x);
		gsl_vector_free(ss);
		gsl_multimin_fminimizer_free (s);
		free(par);
		par=NULL;


		return status;
	}




	double marg_copula_func(const gsl_vector *v, void *params){

		for (int i = 0;i<((RealData *)params)->npar;i++){
			((RealData *)params)->par[i] = gsl_vector_get(v,i);
		}

		//return neg_lhood_marginal_copula(((RealData *)params)->par, &((RealData *)params)->npar, ((RealData *)params)->n, ((RealData *)params)->col, ((RealData *)params)->x); 

		return (neg_lhood_marginal_copula_optim(((RealData *)params)->npar, ((RealData *)params)->par, params));		
	}


	int gsl_marg_copula_func(void *ex, double *res){

		printf("Inside Function for computing Gaussian Copula and Marginal Likelihood\n");
		gsl_set_error_handler_off();
		RealData *par1 = (RealData *) ex;
		const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex2;
		gsl_multimin_fminimizer *s = NULL;
		gsl_vector *ss, *x;
		gsl_multimin_function minex_func;

		size_t iter = 0;
		int status;
		double size;

		// * Starting point * /
		x = gsl_vector_alloc((size_t)par1->npar);
		for (int i = 0;i<par1->npar;i++){
			//    printf("%f\n",par1->par[i]);
			gsl_vector_set(x, i, par1->par[i]);
		}


		// * Set initial step sizes to a fixed value * /
		ss = gsl_vector_alloc((size_t)par1->npar);
		gsl_vector_set_all(ss, 0.001);


		// * Initialize method and iterate * /
		minex_func.n = par1->npar;
		minex_func.f = marg_copula_func;
		minex_func.params = (void *)par1;

		s = gsl_multimin_fminimizer_alloc(T, (size_t)par1->npar);
		gsl_multimin_fminimizer_set(s, &minex_func, x, ss);

		//printf("Initial parameters for Final MLE\n");
		//gsl_vector_fprintf(stdout, s->x, "%f");
		//printf("Initial step sizes for all parameters\n");
		//gsl_vector_fprintf(stdout, ss, "%f");
		//printf("Number of parameters = %ld\n",minex_func.n);

		//  gsl_multimin_fminimizer_x(const gsl_multimin_fminimizer *s);
		//gsl_multimin_fminimizer_minimum(const gsl_multimin_fminimizer *s);
		//gsl_multimin_fminimizer_size(const gsl_multimin_fminimizer *s);

		do
		{
			iter++;
			status = gsl_multimin_fminimizer_iterate(s);
			//printf("Function value = %f\n",s->fval);

			if (status != GSL_SUCCESS){
				printf ("error: %s\n", gsl_strerror (status));
				status=GSL_CONTINUE;
			}

			// printf("status gsl_multimin_fminimizer_iterate = %d\n",status);

			//if (status)
			//break;

			size = gsl_multimin_fminimizer_size(s);
			//    printf("size = %g\n",size);

			status = gsl_multimin_test_size(size, 1e-14);// 1e-14 is the final absolute tolerance for the Final MLE of Gaussian Copula for SnedecorMural Image; 1e-20 is the default absolute tolerance. 
			// printf("status gsl_multimin_test_size = %d\n",status);

			if (status == GSL_SUCCESS)
			{
				printf ("converged to minimum at Iteration = %ld, Minimum Function value = %f, step size = %g, and following MLE\n",iter, s->fval, size);
				gsl_vector_fprintf(stdout, s->x, "%f");
				break;
			}

			// printf ("Iteration = %ld, Minimum Function value = %f, step size = %g, and following MLE\n",iter, s->fval, size);
			// gsl_vector_fprintf(stdout, s->x, "%f");
		}
		while (status == GSL_CONTINUE && iter < 10000);

		//printf("Final MLE Results\n");

		//printf ("Iteration=%ld, Minimum log-likelihood value= %f, and following MLE estimates\n",iter,s->fval);
		//gsl_vector_fprintf(stdout, s->x, "%f");

		if (res){
			for (int i = 0;i<par1->npar;i++){
				res[i] = gsl_vector_get(s->x,i);
			}
		}

		// Free Memory
		gsl_vector_free(x);
		gsl_vector_free(ss);
		gsl_multimin_fminimizer_free (s);
		//free(par1);
		par1=NULL;
		gsl_set_error_handler(NULL);
		return status;
	}



	void findMLE(double **data, int r, int c, int *npam,double *res_par, double *res_init_par){
		clock_t begin = clock();

		//int n_total_par = 9;

		int n_total_par = *npam;
		double *par_init = create_1D_array(&n_total_par);

		//fill_1D_array(par_init, &n_total_par, 0.1);
		//double par_init[] = {1.429023, 1.845695, 2.224899, 2.401129, 4.615089, 7.253827, 0.8534474, 0.5835788, 0.8647795};

		double *data_col = create_1D_array(&r);
		int n_marg_init_par = 2;
		double *tmp_init = create_1D_array(&n_marg_init_par);

		//double *data_col = create_1D_array(&r);
		//extract_col(data, r, c, data_col, r, 0);
		//mle_marginal(data_col, r, tmp_init);

		for (int i = 0;i<c;i++){
			printf("Extract Data Column = %d\n",i+1);
			extract_col(data, r, c, data_col, r, i);
			//printVector(data_col,&r);
			mle_marginal(data_col, r, tmp_init);
			//gsl_marginal_func(data_col,r, tmp_init);
			//printVector(tmp_init, &n_marg_init_par);
			par_init[i] = tmp_init[0];
			par_init[3+i] = tmp_init[1];
		}
		//printVector(par_init,&n_total_par);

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

		//if (par_init[6]<-0.95 || par_init[6]>0.95) par_init[6] = sign(par_init[6])*0.95;
		//if (par_init[7]<-0.95 || par_init[7]>0.95) par_init[7] = sign(par_init[7])*0.95;
		//if (par_init[8]<-0.95 || par_init[8]>0.95) par_init[8] = sign(par_init[8])*0.95;

		printf("Initial Parameters for Optimization\n");
		printVector(par_init,&n_total_par);
		if (res_init_par) {memcpy(res_init_par,par_init,(size_t)n_total_par*sizeof(double));}

		// Cited from the C-version of "Nelder-Mead Algorithm" in testmin.c file
		const double abstol = -INFINITY; // -1e30 Change Absolute Tolerance Value for Negative-valued functions.Previous value was 1e-20. Can be set to -INFINITY, as well.
		const double reltol = 1e-20;
		const double alp  = 1.0; // default  reflection factor * /
		const double bet   = 0.5; // default contraction factor * /
		const double gamma  = 2.0; // default expansion factor * /
		const int    trc    = 0;   // trace off(0) or on(1) * /
		int fail, fncnt, maxit=10000;
		double fmin;

		RealData *Y_dat;
		Y_dat = malloc(sizeof(RealData));
		double *par_final = create_1D_array(&n_total_par);

		//par_init = {1.429023, 1.845695, 2.224899, 2.401129, 4.615089, 7.253827, 0.8534474, 0.5835788, 0.8647795};

		Y_dat->n = r;
		Y_dat->col = c;
		Y_dat->x = data;

		//nelder_mead_min(n_total_par, par_init, par_final, &fmin, neg_lhood_marginal_copula_optim, &fail, abstol, reltol, Y_dat, alp, bet, gamma, trc, &fncnt, maxit);

		nelder_mead_min_1(n_total_par, par_init, par_final, &fmin, neg_lhood_marginal_copula_optim, &fail, abstol, reltol, Y_dat, alp, bet, gamma, trc, &fncnt, maxit);

		printf("fail = %d, fncnt = %d\n",fail,fncnt);
		for (int i = 0; i < (n_total_par); i++) printf("sol[%d] = %f ",i, par_final[i]);
		printf("min value = %f\n", fmin);

		printf("Final MLE estimates of Parameters after Optimization\n");
		printVector(par_final,&n_total_par);

		if (res_par) {memcpy(res_par,par_final,(size_t)n_total_par*sizeof(double));}

		//Free Memory
		free_1D_array(par_final);
		free(Y_dat);
		Y_dat=NULL;
		free_1D_array(data_col_1);
		free_2D_array(res, &r);
		free_1D_array(tmp_init);
		free_1D_array(data_col);
		free_1D_array(par_init);
		clock_t end = clock();
		printf("\n MLE Single-Component using Nelder-Mead (C-version of R-optim) optimizer Program's total Execution Time = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);
		return;
	}

	void findMLE_gsl1(double **data, int r, int c, int *npam, double *res_par, double *res_init_par){
		clock_t begin = clock();

		int n_total_par = *npam;
		double *par_init = create_1D_array(&n_total_par);

		double *data_col = create_1D_array(&r);
		int n_marg_init_par = 2;
		double *tmp_init = create_1D_array(&n_marg_init_par);

		for (int i = 0;i<c;i++){
			printf("Extract Data Column = %d\n",i+1);
			extract_col(data, r, c, data_col, r, i);
			//printVector(data_col,&r);
			gsl_marginal_func(data_col,r, tmp_init);
			//printVector(tmp_init, &n_marg_init_par);
			par_init[i] = tmp_init[0];
			par_init[3+i] = tmp_init[1];
		}
		//printVector(par_init,&n_total_par);

		double **res = create_2D_array(&r,&c);

		kumaraCdfMatrix_MLE(data, &r, &c,res, par_init, c, par_init+c,c);
		norm_Inv_Matrix_MLE(&r, &c,res);

		double *data_col_1 = create_1D_array(&r),temp=0;
		int count = -1;
		//printMatrix(res,&r,10,&c,0);
		for (int i = 0;i<(c-1);i++){
			extract_col(res, r, c, data_col, r, i);
			for (int j = i+1;j<c;j++){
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
		if (res_init_par) {memcpy(res_init_par,par_init,(size_t)n_total_par*sizeof(double));}

		RealData *Y_dat;
		Y_dat = malloc(sizeof(RealData));
		double *par_final = create_1D_array(&n_total_par);
		Y_dat->n = r;
		Y_dat->col = c;
		Y_dat->x = data;
		Y_dat->npar = n_total_par; // Used by gsl_marg_copula_func()
		Y_dat->par = par_init; // Used by gsl_marg_copula_func()
		int status;
		status = gsl_marg_copula_func((void *)Y_dat, par_final);

		printf ("error: %s\n", gsl_strerror(status));
		printf("status = %d\n",status);


		printf("Final MLE estimates of Parameters after Optimization\n");
		printVector(par_final,&n_total_par);

		if (res_par) {memcpy(res_par,par_final,(size_t)n_total_par*sizeof(double));}

		//Free Memory
		free_1D_array(par_final);
		free(Y_dat);
		Y_dat=NULL;
		free_1D_array(data_col_1);
		free_2D_array(res, &r);
		free_1D_array(tmp_init);
		free_1D_array(data_col);
		free_1D_array(par_init);
		clock_t end = clock();
		printf("\n MLE Single-Component using Nelder-Mead GSL optimizer Program's total Execution Time = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);
		return;
	}

	void findMLE_new1(double **data, int r, int c, int *npam, double *res_par, double *res_init_par){

		clock_t begin = clock();

		int n_total_par = *npam;
		double *par_init = create_1D_array(&n_total_par);

		double *data_col = create_1D_array(&r);
		int n_marg_init_par = 2;
		double *tmp_init = create_1D_array(&n_marg_init_par);

		for (int i = 0;i<c;i++){
			printf("Extract Data Column = %d\n",i+1);
			extract_col(data, r, c, data_col, r, i);
			//printVector(data_col,&r);
			mle_marginal_new1(data_col, r, tmp_init);

			par_init[i] = tmp_init[0];
			par_init[3+i] = tmp_init[1];
		}
		//printVector(par_init,&n_total_par);

		double **res = create_2D_array(&r,&c);

		kumaraCdfMatrix_MLE(data, &r, &c,res, par_init, c, par_init+c,c);
		norm_Inv_Matrix_MLE(&r, &c,res);

		double *data_col_1 = create_1D_array(&r),temp=0;
		int count = -1;

		for (int i = 0;i<(c-1);i++){
			extract_col(res, r, c, data_col, r, i);
			for (int j = i+1;j<c;j++){

				extract_col(res, r, c, data_col_1, r, j);

				//temp = gsl_stats_correlation(data_col, 1, data_col_1, 1, (size_t)r);

				temp = cor(data_col,&r,data_col_1,&r);

				par_init[6+(++count)] = temp;
			}
		}

		printf("Initial Parameters for Optimization\n");
		printVector(par_init,&n_total_par);

		if (res_init_par) {memcpy(res_init_par,par_init,(size_t)n_total_par*sizeof(double));}

		// Cited from the Newer C-version of "Nelder-Mead Algorithm" in testminstat_new.c file
		const double reltol = 1e-8; // Default value = 1e-20; New value = 1e-6 or 1e-8
		const double h = 1;
		int fail, maxit=10000; // Previous/Default Iterations: 10000
		double fmin;

		RealData *Y_dat;
		Y_dat = malloc(sizeof(RealData));
		Y_dat->n = r;
		Y_dat->col = c;
		Y_dat->x = data;

		fail = nelder_mead(neg_lhood_marginal_copula_optim, n_total_par, &fmin, par_init, Y_dat, h, reltol, maxit);

		printf("Function Count  = %d\n",fail);
		//if (fail>=maxit){printf("Convergence Failed\n");}
		if (fail>maxit){printf("Convergence Failed\n");}
		for (int i = 0; i < (n_total_par); i++) printf("sol[%d] = %f ",i, par_init[i]);
		printf("min value = %f\n", fmin);

		printf("Final MLE estimates of Parameters after Optimization\n");
		printVector(par_init,&n_total_par);

		if (res_par) {memcpy(res_par,par_init,(size_t)n_total_par*sizeof(double));}

		//Free Memory
		free(Y_dat);
		Y_dat=NULL;
		free_1D_array(data_col_1);
		free_2D_array(res, &r);
		free_1D_array(tmp_init);
		free_1D_array(data_col);
		free_1D_array(par_init);
		clock_t end = clock();
		printf("\n MLE Single-Component using Nelder-Mead RR(new) optimizer Program's total Execution Time = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);
		return;
	}



