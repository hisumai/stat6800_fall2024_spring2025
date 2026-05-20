/* C Code (Without Main function) to apply Expectation-Maximization (EM) algorithm for computing parameter estimates of finite-component Mixture Model, where, the underlying distribution is Gaussian Copula Model with Kumaraswamy Distribution for K-components.*/

/* Here, negative log-likelihood computation comes from MLE code shared by Prof. Maitra (in file findKswamyGaussCopula3DNMM_v1.c)*/

/* Here, memory allocation and deallocation is done by functions declared in <array_sep25.h> header file.*/


/*
   To compile: $ make 

// For Memory Leaks Compilation (For gdb or valgrind)
gcc -o em em.c data_IO.o nelder_mead_min_sep25.o Kumaraswamy_sep25.o as241_sep25.o kmeans_sep25.o util_sep25.o kmeans++_sep25.o image_quantization.o findKswamyGaussCopula3DNMM1_v1.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -lRmath -lpng -g

// To run valgrind
valgrind --tool=memcheck --leak-check=yes --show-reachable=yes --num-callers=20  --track-fds=yes --track-origins=yes -v ./em -d <Data File> -k <k-means Cluster Partition MLE Parameter Estimaes Output File> -p <K-means Component Probability Output File>

// For Memory Leaks Compilation (For gcc flag -fsanitize=address)
gcc -o em em.c data_IO.o nelder_mead_min_sep25.o Kumaraswamy_sep25.o as241_sep25.o kmeans_sep25.o util_sep25.o kmeans++_sep25.o image_quantization.o findKswamyGaussCopula3DNMM1_v1.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -lRmath -lpng -g -fsanitize=address -fno-omit-frame-pointer

To execute:
./em -d <Data File> -k <k-means Cluster Partition MLE Parameter Estimaes Output File> -p <K-means Component Probability Output File>
OR
./em -d <Data File> -g <number of components>

Ex: ./em -d data_RGB_snedecorMural.txt -k ./data_RGB_snedecorMural_Kmeans_Pars_Values.out -p ./data_RGB_snedecorMural_Kmeans_Pi_values.out [Using Initial Values from K-means MLE].

Ex: ./em -d data_RGB_snedecorMural.txt -g 16 [Using Initial values through Random Initialization Process].

*/

#include "header_files.h" /* Some necessary header files including that of nelder-mead-min algorithm are defined here. */
#include "constants1.h" /* Some constants, such as number of parameters, number of components, tolerance values, etc. are defined here. */
#include "data_IO.h" /* It contains data input-output functions, including that for handling files, especially the functions for reading data and saving output to a file.*/
#include "em1.h" /* Header file for functions declared in this source file <em1.c>. */

#include "nelder_mead_min_sep25.h" /* Shared from Prof. Maitra's MLE C code on Sep 09, 2025. */
#include "findKswamyGaussCopula3DNMM1_v1.h" /* Shared from Prof. Maitra's MLE C code on Sep 09, 2025. */
#include "array_sep25.h" /* Shared from Prof. Maitra's MLE C code on Sep 09, 2025. */

#define MAX_N 1000000u /* MAX_N denotes Maximum array size for declaring 1d-array or 2d-array throughout the execution cycle of this code.*/

#define TRUNCATE(X) ( (X) <= (1e-162)) ? ( r8_normal_01_cdf_inverse(1e-162) ) : (( X >= (1-(1e-162))) ? ( -r8_normal_01_cdf_inverse(1e-162) ) : ( r8_normal_01_cdf_inverse(X)) );

/* Following arrays are statically defined with MAX_N size for use in the function "llhd3DKumaraswamyGaussiancopulas_EM"*/
//static double Z[3][MAX_N];
//static double ZtZ[MAX_N][6];
//static double traceofinvcorrminusIxZtZ[MAX_N];
//static double marg_llhd[MAX_N];

/* Structure Definition for use with Nelder-Mead algorithm.*/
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


/* Component Density Function, Gaussian Copula with Kumaraswamy Marginal distribution, for a Row of Data and for a Row of parameters. Updated version on Aug 21, 2025, Aug 26, 2025
   Here function is applicable for both original or transposed data; *data is data-row (original)/column(transposed) vector.*/
double comp_density_EM(double *data, int len, double *alpha, double *beta, 
		       double *rho, int data_col, int comp_num)
	/*double *data = a vector (or, a column) of data.
	  int len = length of the input vector of data.
	  double *alpha = a pointer to an one-dimensioal array of type double of length-3 for alpha-parameter values.
	  double *beta = a pointer to an one-dimensioal array of type double of length-3 for beta-parameter values.
	  double *rho = a pointer to an one-dimensioal array of type double of length-3 for rho-parameter values.
	  int data_col = To denote which column of data is called for computing component density function value (Unused).
	  int comp_num = To denote which component's parameters are used (Unused variable).*/
{
	double det=0, log_density=0, R[6], res_data[len], ZtZ[6]={0,0,0,0,0,0}, gauss_res=0, log_marg_density = 0;	

	det = detcorr3mat(rho[0], rho[1], rho[2]); /* Cited from <findKswamyGaussCopula3DNMM_v1.c> file.*/
	invcorr3matminusI(R, rho[0], rho[1], rho[2], det); /* Cited from <findKswamyGaussCopula3DNMM_v1.c> file.*/

	for (int i = 0; i < len; i++){
		res_data[i] = TRUNCATE(pKumaraswamy(data[i],alpha[i], beta[i])); /*Cited from <Kumaraswamy.c> */		
	}

	/* **** Gaussian Copula Kernel Computation cited from <findKswamyGaussCopula3DNMM_v1.c> file.*/
	ZtZ[0] = SQ(res_data[0]);
	ZtZ[1] = SQ(res_data[1]);
	ZtZ[2] = SQ(res_data[2]);
	ZtZ[3] = res_data[0] * res_data[1];
	ZtZ[4] = res_data[0] * res_data[2];
	ZtZ[5] = res_data[1] * res_data[2];

	for (int i = 0;i<6;i++){
		gauss_res += ZtZ[i] * R[i];
		if ( i > 2)
			gauss_res += ZtZ[i] * R[i];
	}

	// Compute log marginal density
	for (int i = 0;i<len;i++){
		log_marg_density += log(alpha[i])+log(beta[i])+(alpha[i]-1)*log(data[i])+(beta[i]-1)*log(1-pow(data[i],alpha[i]));
	}

	// Compute log component density.
	log_density = -log(det)/2 -gauss_res/2 + log_marg_density;

	//printf("log_density = %f\n",log_density);

	if (!isfinite(log_density)){
		printf("res_data[%d] = %f, res_data[%d] = %f, res_data[%d] = %f\n", 0,res_data[0], 1,res_data[1], 2,res_data[2]);
		printf("log_density = %f, -log(det)/2 = %f, -gauss_res/2 = %f, log_marg_density = %f\n",log_density, -log(det)/2 ,-gauss_res/2,(log_marg_density));
	}

	return log_density;
}


/* Observed Data log-likelihood function for checking convergence at iteration level of algorithm (Aug 21, 2025). Here, arr is transposed data; hence dimensions: r = col_data = 3; c = row_data = n. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).*/
double obs_lhood(double **arr, int r, int c, double **par, int rpar, double *pi)
	/* double **arr = Pointer-to-pointer of type double to a 2d-array of data of dimensions 3-by-n.
	   int r = Number of Rows in 2d-array arr. Here, r = 3.
	   int c = Number of Columns in 2d-array arr. Here, c = n (sample size).
	   double **par = Pointer-to-pointer of type double to a 2d-array of parameter estimates of dimensions rpar-by-9. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
	   int rpar = Number of components.
	   double *pi =  Pointer of type double to a rpar-length 1d-array of \pi_g component probability values. */
{

	double alpha[r], beta[r], rho[r], outer_sum=0,inner_sum,f_g, data[r];/* Here, data is used to extract data column from transposed data (arr) */
	int k;

	for (int i = 0;i<c;i++){
		inner_sum=0;
		data[0]=arr[0][i];
		data[1]=arr[1][i];
		data[2]=arr[2][i];

		for (int j = 0;j<rpar;j++){
			f_g=0;
			k = 0;

			for (int i = 0;i<r;i++){
				alpha[i] = par[j][k++]; 
				beta[i] = par[j][k++];
			}			
			memcpy(&rho[0],&par[j][k],(size_t)r*sizeof(double));

			/* Component Density function is computed for gth component. */
			f_g = exp(comp_density_EM(&data[0],r,&alpha[0],&beta[0],&rho[0],i,j));

			inner_sum += (pi[j]*f_g);
		}
		outer_sum += log(inner_sum);
	}
	return outer_sum;
}

double log_marg_moment(double alpha, double beta, int n){
	return (log(beta) + lgamma(1 + (n/alpha)) + lgamma(beta) - lgamma(1 + (n/alpha) + beta));
}

double log_marg_median(double alpha, double beta){
	return ((1/alpha)*log(1-pow(2,-1/beta)));
}

double marg_sd(double alpha, double beta){
	return ( sqrt( exp(log_marg_moment(alpha,beta,2)) - pow(exp(log_marg_moment(alpha,beta,1)),2) ) );
}

/*computation of Complete-data log-likelihood function, as cited from Prof. Maitra's source code file <findKswamyGaussCopula3DNMM_v1.c> on Aug 18, 2025*/
double llhd3DKumaraswamyGaussiancopulas_EM(double alphas[], double betas[],
							 double rhos[], double **X,
							 unsigned int n, double **pmat, double *pi, int g) 
	/* double alphas[] = 1d-array of type double for alpha parameters.
	   double betas[] = 1d-array of type double for beta parameters.
	   double rhos[] = 1d-array of type double for rho parameters.
	   double **X = Pointer-to-pointer of type double to a 2d-array of data of dimensions 3-by-n.
	   unsigned int n = Number of columns (or, sample size) in data (**X).
	   double **pmat = Pointer-to-pointer of type double to a 2d-array of Weighted-Probability-Matrix of dimensions n-by-K, where K = Number of Components.
	   double *pi = Pointer of type double to a K-length 1d-array of component probabilities.
	   int g = fixed component number applicable in each function call. In fact, pmat and pi, defined above, will correspond to g-th column and g-th entry in each function call.*/
{

	/* X is a 3 x n matrix (makes it easier to pass pointers)
	 * alphas, betas and rhos are trivariate vectors
	 * invcorrminusI is 6-variate vector storing R^-1 - I in packed
	 * upper-triangular format
	 * */

	/* Here, MAX_N, below, is defined in the Pre-processor stage. Likewise, 1d-arrays and 2d-arrays of Z[3][n], ZtZ[n][6], traceofinvcorrminusIxZtZ[n], marg_llhd[n], have been statically declared in the global scope, at the beginning of the source file. These arrays are VLA (or, Variable-length array) which are allocated memory on stack during run-time, depending on value of "n". When too many of such VLAs are declared within the same function scope, depending on the value of "n", the total allocated memory space can exceed the system-allocated stack size, which typically is 8192 KiloBytes, in which case, we get the "Segmentation Fault (Core Dumped)" error. At the same time, since this function is to be repeatedly called by the nelder_mead algorithm until convergence, dynamic-memory allocation and deallocation is avoided in order to limit the running time of the function. So, to handle this problem, one way is to rely on statically-defined arrays in the global scope by pre-defining a chunk of memory for storage throughout the execution of the code. So, during repeated function calls, a subset of memory is utilized from the larger allocated memory space, and is free'd automatically when the function call terminates. But, this method has its downside as well, as in, it may not be applicable for recursive calls or when reentrant function is required, both of which are not applicable in this case, though.*/

	if (n>MAX_N){
		fprintf(stderr,"Sample size = %u exceed Maximum Memory allocated size = %u\n",n,MAX_N);
		return EXIT_FAILURE;
	}
	double llhd = 0;
	double detcorr = detcorr3mat(rhos[0], rhos[1], rhos[2]);
	double invcorrminusI[6];
	//double traceofinvcorrminusIxZtZ[n]; 
	//double marg_llhd[n];
	
	//double Z[3][n];
	//double ZtZ[n][6];
	//double traceofinvcorrminusIxZtZ[n];
	//double marg_llhd[n];
	
	double **Z, **ZtZ, *traceofinvcorrminusIxZtZ, *marg_llhd;
	MAKE_MATRIX(Z,(size_t)3,(size_t)n);
	MAKE_MATRIX(ZtZ,(size_t)n,(size_t)6);
	MAKE_VECTOR(traceofinvcorrminusIxZtZ,(size_t)n);
	MAKE_VECTOR(marg_llhd,(size_t)n);
	
	//printf("Inside llh3D function\n");
	
	for (unsigned int i = 0;i<3;i++){
		memset(Z[i],0,(size_t)n * sizeof(double)); /* stores ith Norm-Inverse(Marginal CDf) in 3xn format */
	}	
	for (unsigned int i = 0;i<n;i++){
		memset(ZtZ[i],0,(size_t)6 * sizeof(double)); /* stores ith Z'Z in upper-triangular format */
	}

	memset(traceofinvcorrminusIxZtZ,0,(size_t)n*sizeof(double));
	//double prob_g = pi[g];
	memset(marg_llhd,0,(size_t)n * sizeof(double));

	if (detcorr <= 0) {
		printf("correlation matrix with determinant = %f is singular\n", detcorr);
		return -INFINITY;
	}

	/* the copula part of the likelihood function is calculated first */
	invcorr3matminusI(invcorrminusI, rhos[0], rhos[1], rhos[2], detcorr);
	//printf("%f %f\n",invcorrminusI[0],detcorr);
	for (unsigned int i = 0; i < 3; i++) {
		for (unsigned int j = 0; j < n; j++) {
			Z[i][j] = TRUNCATE(pKumaraswamy(X[i][j], alphas[i], betas[i]));
		}
	}

	for (unsigned int i = 0; i < n; i++) {
		ZtZ[i][0] = SQ(Z[0][i]);
		ZtZ[i][1] = SQ(Z[1][i]);
		ZtZ[i][2] = SQ(Z[2][i]);
		ZtZ[i][3] = Z[0][i] * Z[1][i];
		ZtZ[i][4] = Z[0][i] * Z[2][i];
		ZtZ[i][5] = Z[1][i] * Z[2][i];
	}

	for (unsigned int j = 0;j<n;j++){
		for (unsigned int i = 0; i < 6; i++) {
			traceofinvcorrminusIxZtZ[j] += ZtZ[j][i] * invcorrminusI[i];
			if (i > 2)
				traceofinvcorrminusIxZtZ[j] += ZtZ[j][i] * invcorrminusI[i];
		}
	}

	for (unsigned int j = 0;j<n;j++){
		for (unsigned int i = 0; i < 3; i++){
			marg_llhd[j] += lKumaraswamy(1, &X[i][j], alphas[i], betas[i]);
		}
	}

	for (unsigned int i = 0;i<n;i++){		
		//llhd += pmat[i][g]*(log(prob_g) - log(detcorr)/2 - traceofinvcorrminusIxZtZ[i]/2 + marg_llhd[i]);
		llhd += (pmat[i][g]*( -log(detcorr)/2 - traceofinvcorrminusIxZtZ[i]/2 + marg_llhd[i]));
	}
	
	FREE_VECTOR(marg_llhd);
	FREE_VECTOR(traceofinvcorrminusIxZtZ);
	FREE_MATRIX(ZtZ);
	FREE_MATRIX(Z);
	
	return llhd;
}






/* Negative_log-Lhood_EM function (or, the objective function) called by Nelder-Mead algorithm, on transposed data (3xn). Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).*/
double neg_lhood_EM(int npar, double *par, void *ex)
	/* int npar = Number of parameters to be optimized for use in objective function.
	   double *par = Pointer of type double to a 1d-array of parameters to be optimized. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
	   void *ex = Structure of type RealData (defined at the beginning of code) which contains data, and other information, required to compute the value of the objective function.*/
{

	RealData *ex1 = (RealData *)ex;

	/* Following code snippet cited from Prof. Maitra's source file <findKswamyGaussCopula3DNMM_v1.c> */
	double lhood = 0, alphas[3], betas[3], corrs[3];
	unsigned int l = 0, k = 0;

	/*for (unsigned int i = 0; i < 3; i++) {
	  alphas[i] = par[i];
	  betas[i] = par[(npar-6)+i];
	  corrs[i] = par[(npar-3)+i];
	  }*/

	//memcpy(&alphas[0],&par[0],(size_t)3*sizeof(double));
	//memcpy(&betas[0],&par[npar-6],(size_t)3*sizeof(double));
	//memcpy(&corrs[0],&par[npar-3], (size_t)3*sizeof(double));

	for (int i = 0;i<3;i++){
		alphas[i] = par[k++]; 
		betas[i] = par[k++];
	}

	memcpy(&corrs[0],&par[k],(size_t)3*sizeof(double));

	//printf("%f %f %f\n",alphas[0],betas[0],corrs[0]);
	while (l < 3) {
		//if ((fabs(log_marg_moment(alphas[l],betas[l],1)-log_marg_median(alphas[l],betas[l]))>1e-4) || marg_sd(alphas[l],betas[l])>5e-2 || (fabs(corrs[l]) > 0.99)) {
		// if ((fabs(log_marg_moment(alphas[l],betas[l],1)-log_marg_median(alphas[l],betas[l]))>1e-4) || (fabs(corrs[l]) > 0.99)) {
		//if ((MIN(alphas[l], betas[l]) <= 1) || (fabs(corrs[l]) > 0.90)){
		if ((MIN(alphas[l], betas[l]) < 2) || (fabs(corrs[l]) > 0.90)){	
			//if ((MIN(alphas[l], betas[l]) <= 1e-5) || (fabs(corrs[l]) > 0.99)) {
			//if ((MIN(alphas[l], betas[l]) < 1) || (MAX(alphas[l], betas[l]) > 100) || (fabs(corrs[l]) > 0.99)){
			//if ((MIN(alphas[l], betas[l]) < 1) || (MAX(alphas[l], betas[l]) > 6) || (fabs(corrs[l]) > 0.99)){	
			lhood = INFINITY;
			break;
		}
		l++;
		}
		//printf("%f %f %f\n",alphas[1],betas[1],corrs[1]);
		if (isfinite(lhood)) {
			//printf("%f\n",detcorr3mat(corrs[0], corrs[1], corrs[2]));
			if (detcorr3mat(corrs[0], corrs[1], corrs[2]) < 1e-5) {
				lhood = INFINITY;
			} else {
				//printf("%d\n",ex1->n);
				//printVector()
				lhood = -llhd3DKumaraswamyGaussiancopulas_EM(alphas, betas, corrs, ex1->x, (unsigned int) ex1->n, ex1->pmat, ex1->par, ex1->group);
			}
		}
		
		//printf("log-likelihood from neg_lhood_EM = %f\n",lhood);

		return (lhood);
		}





		/* Updated E-step function, as on Aug 28, 2025, for computing weighted-probability matrix, for transposed data of dimensions 3xn, where, r = col_data (Original columns (3)), and c = row_data (original "n"). Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).*/
		void pmat_func(double **data, int r, int c, double **par, int rpar, double *pi, double **pmat)
			/* double **data = Pointer-to-pointer of type double to a 2d-array of data of dimensions 3-by-n.
			   int r = Number of rows in data. Here, r = 3.
			   int c = Number of Columns in data. Here, c = n (sample size).
			   double **par = Pointer-to-pointer of type double to a 2d-array of parameters of dimensions rpar-by-9.
			   Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
			   int rpar = Number of components.
			   double *pi = Pointer of type double to a rpar-length 1d-array of \pi_g component probability values.
			   double **pmat = Pointer-to-pointer of type double to a 2d-array of Weighted-Probability-Matrix of dimensions c-by-rpar.*/
		{

			double alpha[r], beta[r], rho[r], arr[r], sum, max;
			int k, flag;

			for (int i = 0;i<rpar;i++){
				k = 0;
				for (int m = 0;m<r;m++){
					alpha[m] = par[i][k++]; 
					beta[m] = par[i][k++];
				}

				memcpy(&rho[0],&par[i][k],(size_t)r*sizeof(double));

				/* Computation of Numerator of p_{j,g},i.e. each entry in the weighted probability matrix.*/
				for (int j = 0;j<c;j++){

					arr[0] = data[0][j];
					arr[1] = data[1][j];
					arr[2] = data[2][j];					

					//pmat[j][i] = pi[i]*exp(comp_density_EM(&arr[0],r,&alpha[0],&beta[0],&rho[0],j,i)); // Here, comp_density_EM function returns logarithmic form of component density function value.

					// p_{j,g} numerator computed in logarithmic form.
					 pmat[j][i] = (log(pi[i]) + comp_density_EM(&arr[0],r,&alpha[0],&beta[0],&rho[0],j,i));
				}	
			}

			// Following code snippet for dealing with very small values of numerator of log p_{j,g}, computed above.
			for (int j = 0; j < c; j++) {
			  max=pmat[j][0];
			  for (int i = 1; i < (rpar); i++) {
			  if (pmat[j][i]>max) max = pmat[j][i];	
			  }
			//printf("j = %d, max = %f\n",j,max);
			for (int i = 0;i<rpar;i++){
			pmat[j][i] = pmat[j][i] - max; // max here is log(max) = max_g(log(pmat[j][i])), pmat numerator.
			//printf("%f\n",pmat[i][j]);
			pmat[j][i] = exp(pmat[j][i]); //pmat[j][i] on RHS is in log form. pmat[j][i] on LHS is (pi_g*f_g)/max
			}				
			}

			/* Updating p_{j,g} by dividing by rowSum() of each row of weighted-probability matrix in a normal manner.*/
			/*for (int i = 0; i < c; i++) {
				sum = 0.0;
				for (int j = 0; j < rpar; j++) {
					sum += pmat[i][j];
				}
				for (int j = 0; j < rpar; j++) {
					pmat[i][j] /= sum;
				}				
			}*/

			/* Updating p_{j,g} by dividing by rowSum() of each row of weighted-probability matrix and ensuring that if the rowSum()=0 or not finite, then, apply the fix on each row such that replace the maximum with 0.999 only once, and replace other values with 0.001/(K-1).*/
			for (int i = 0; i < c; i++) {
			  sum = 0.0;
			  for (int j = 0; j < rpar; j++) {
			  sum += pmat[i][j];
			  }
			//printf("i = %d, sum = %f, = %g, = %e\n",i,sum,sum,sum);
			if (isfinite(sum) && sum>0){
			for (int j = 0; j < rpar; j++) {
			pmat[i][j] /= sum;
			}
			} else {
			max = max_ind_EM(pmat[i],&rpar);
			//printf("max = %f\n",max);
			flag = 0;
			for (int j = 0; j < rpar; j++) {
			//pmat[i][j] = (pmat[i][j]==max)?(0.999):(0.001/(rpar-1));
			if (pmat[i][j]==max && !flag){
			pmat[i][j] = 0.999; 
			flag = 1;
			}
			else 
			pmat[i][j] = 0.001/(rpar-1);
			}	
			}				
			}

			return;
		}




		/* M-step-1 function to compute \pi_g (gth component's probability) from each iteration. Here, \pi_g = \sum_{j=1}^{n}(\pi_{j,g})/sum_{g=1}^{K}{\sum_{j=1}^{n}(\pi_{j,g})} implemented below. Latest M-step-1 function to compute \pi_g, as on Aug 28, 2025.*/
		void M_step_1_EM_new(double **prob_mat, double *pi, int r, int g) 
			/* double **prob_mat = Pointer-to-pointer of type double to a 2d-array of        		Weighted-Probability-Matrix of dimensions r-by-g.
			   double *pi = Pointer of type double to a rpar-length 1d-array of \pi_g component probability values.
			   int r = Number of observations of data (sample size).
			   int g = Number of components.*/
		{
			double sum,sum_total=0;

			for (int j = 0; j < g; j++) {
				sum=0;
				for (int i = 0; i < (r); i++) {
					sum += prob_mat[i][j];
					sum_total += prob_mat[i][j];
				}
				pi[j] = sum;
				//printf("Inside M_step_1_EM_new func: pi[%d] = %f, sum = %f\n",j,pi[j],sum);
			}
			//printf("sum_total = %f\n",sum_total);
			for (int j = 0;j<g;j++){
				pi[j]/=sum_total;
			}
			return;
		}


		/* M_step_2 function is the function that calls Nelder-Mead algorithm during M-step, of each iteration of the final EM algorithm. Latest version of this function is Updated on Aug 21, 2025 followed by another update on Aug 28, 2025. Here, data is transposed data (3xn), where, [rdata = 3]*[cdata = n]. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).*/
		void M_step_2_EM_new(double **data, int rdata, int cdata, double **par, int rpar, int cpar, double **prob_matrix, double *pi, int iter, int *nm_flag)
			/* double **data = Data of type double having dimensions rdata-by-cdata. 
			   int rdata = Number of rows in data. Here, rdata = 3.
			   int cdata = Number of columns in data. Here, cdata = n (sample size).
			   double **par = Parameter Matrix of dimensions rpar-by-cpar. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
			   int rpar = Number of components.
			   int cpar = Number of parameters. Here, cpar = 9.
			   double **prob_matrix = Weighted probability Matrix of dimensions cdata-by-rpar, obtained from E-step, in each iteration of EM algorithm.
			   double *pi = rpar-length 1d-array of component probabilities.
			   int iter = fixed iteration number of EM algorithm when this function is called.
			   int *nm_flag = to denote convergence status of Nelder-Mead nm_flag=1( when fail<>0) and nm_flag=0( when fail=0).*/
		{

			/* Following code snippet is cited from the C-version of "Nelder-Mead Algorithm" in testminstat.c file.*/
			const double abstol = -INFINITY; /* -INFINITY as cited from Prof. Maitra's findKswamyGaussCopula3DNMM_v1.c on Aug 18-19, 2025. Previously, -1e30 was used for Absolute Tolerance Value for Negative-valued functions, and the default tolerance value was 1e-20.*/ 
			const double reltol = 1e-05	; /* Default value 1e-20; Previous value: 1e-4, 1e-06, 1e-3, 1e-08, 1e-10, 1e-05.*/
			//double alp  = 1.0; /* default  reflection factor */
			double alp  = 1.0/2; 
			//double bet   = 0.5; /* default contraction factor */
			double bet   = 0.5/2;
			//double gamma  = 2.0; /* default expansion factor */
			double gamma  = 2.0/2; 
			const int    trc    = 0;   /* trace off(0) or on(1) */  

			int fail, fncnt, maxit=10000; 
			double fmin;

			double *par_init, *par_final;
			MAKE_VECTOR(par_init, cpar);
			MAKE_VECTOR(par_final, cpar);
			RealData *Y_dat;
			Y_dat = malloc(sizeof(RealData));
			Y_dat->n = cdata;
			Y_dat->col = rdata;
			Y_dat->x = data;
			Y_dat->par = pi;
			Y_dat->pmat=prob_matrix;
			//Y_dat->npar=rpar; // Number of Components.
			*nm_flag = 0;
			for (int i = 0;i<rpar;i++){

				printf("\n");
				Y_dat->group = i;

				memcpy(par_init,par[i],(size_t)cpar*sizeof(double));
				printf("Initial Vector for Maximization of %d parameters in Iteration = %d and Component = %d\n",cpar,iter,i+1);
				printVector(par_init,&cpar); /* printVector() defined in <dataIO.h>. */

				nelder_mead_min_2(cpar, par_init, par_final, &fmin, neg_lhood_EM, &fail, abstol, reltol, Y_dat, alp, bet, gamma, trc, &fncnt, maxit); /*From nelder_mead_min_sep25.h file.*/

				printf("fail = %d, fncnt = %d, min value = %f\n",fail,fncnt,fmin);

				if (fail != 0){

					//*nm_flag=1;
					printf("Attempt at NM optimization failed for component = %d and at iteration = %d\n",i+1,iter);	
					//break;

					printf("Re-doing Nelder-Mead Optimization with modified constants alpha=%f/2=%f,beta=%f/2=%f,gamma=%f/2=%f\n",alp,alp/2.0,bet,bet/2.0,gamma,gamma/2.0);	

					memcpy(par_init,par[i],(size_t)cpar*sizeof(double));	
					//printf("Initial Vector for Maximization of %d parameters in Iteration = %d and Component = %d\n",cpar,iter,i+1);
					//printVector(par_init,&cpar);					

					// Second attempt at optimization.
					nelder_mead_min_2(cpar, par_init, par_final, &fmin, neg_lhood_EM, &fail, abstol, reltol, Y_dat, alp/2, bet/2, gamma/2, trc, &fncnt, maxit);

					printf("Second attempt: fail = %d, fncnt = %d, min value = %f\n",fail,fncnt,fmin);
					if (fail!=0){
						*nm_flag=1;
						printf("Second attempt at NM optimization failed for component = %d and at iteration = %d\n",i+1,iter);		
						//break;
					}
				}
				memcpy(par[i],par_final,(size_t)cpar*sizeof(double));
				printf("Final MLE estimates of %d Parameters after Optimization in Iteration = %d and Component = %d\n",cpar,iter,i+1);
				printVector(par[i],&cpar); /* printVector() defined in <dataIO.h>. */			
				printf("\n");
				fflush(stdout);
			}
			//Free Memory
			FREE_VECTOR(par_final);
			FREE_VECTOR(par_init);
			free(Y_dat);    
			return;
		}


		/* M_step_2 function is the function that calls Nelder-Mead algorithm during M-step, of each iteration of the EM algorithm for short-run as part of the Random Initialization Process. Latest version of this function is Updated on Sep 07, 2025. Here, data is transposed data (3xn), where, [rdata = 3]*[cdata = n]. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).*/
		void M_step_2_EM_init_val_new(double **data, int rdata, int cdata, double **par, int rpar, int cpar, double **prob_matrix, double *pi, int iter, int *nm_flag)
			/* double **data = Data of type double having dimensions rdata-by-cdata. 
			   int rdata = Number of rows in data. Here, rdata = 3.
			   int cdata = Number of columns in data. Here, cdata = n (sample size).
			   double **par = Parameter Matrix of dimensions rpar-by-cpar. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
			   int rpar = Number of components.
			   int cpar = Number of parameters. Here, cpar = 9.
			   double **prob_matrix = Weighted probability Matrix of dimensions cdata-by-rpar, obtained from E-step, in each iteration of EM algorithm.
			   double *pi = rpar-length 1d-array of component probabilities.
			   int iter = fixed iteration number of EM algorithm when this function is called.
			   int *nm_flag = to denote convergence status of Nelder-Mead nm_flag=1( when fail<>0) and nm_flag=0( when fail=0).*/
		{

			/* Following code snipper is cited from the C-version of "Nelder-Mead Algorithm" in testminstat.c file.*/
			const double abstol = -INFINITY; /*-INFINITY as cited from Prof. Maitra's findKswamyGaussCopula3DNMM_v1.c on Aug 18-19, 2025. Previously, -1e30 was used for Absolute Tolerance Value for Negative-valued functions, and the default tolerance value was 1e-20.*/ 
			const double reltol = 1e-4	; /* Default value 1e-20; Previous value: 1e-4, 1e-06, 1e-3, 1e-08, 1e-10.*/
			//double alp  = 1.0; /* default  reflection factor */
			double alp  = 1.0/2; 
			//double bet   = 0.5; /* default contraction factor */
			double bet   = 0.5/2;
			//double gamma  = 2.0; /* default expansion factor */
			double gamma  = 2.0/2; 
			const int    trc    = 0;   /* trace off(0) or on(1) */  

			int fail, fncnt, maxit=10000; 
			double fmin;

			double *par_init, *par_final;
			MAKE_VECTOR(par_init, cpar);
			MAKE_VECTOR(par_final, cpar);
			RealData *Y_dat;
			Y_dat = malloc(sizeof(RealData));
			Y_dat->n = cdata;
			Y_dat->col = rdata;
			Y_dat->x = data;
			Y_dat->par = pi;
			Y_dat->pmat=prob_matrix;
			//Y_dat->npar=rpar; // Number of Components.
			*nm_flag = 0;

			for (int i = 0;i<rpar;i++){

				printf("\n");
				Y_dat->group = i;

				memcpy(par_init,par[i],(size_t)cpar*sizeof(double));
				printf("Initial Vector for Maximization of %d parameters in Iteration = %d and Component = %d\n",cpar,iter,i+1);
				printVector(par_init,&cpar); /* printVector() defined in <dataIO.h>. */

				nelder_mead_min_2(cpar, par_init, par_final, &fmin, neg_lhood_EM, &fail, abstol, reltol, Y_dat, alp, bet, gamma, trc, &fncnt, maxit); /*From nelder_mead_min_sep25.h file.*/

				printf("fail = %d, fncnt = %d, min value = %f\n",fail,fncnt,fmin);

				if (fail != 0){

					//*nm_flag=1;
					printf("Attempt at NM optimization failed for component = %d and at iteration = %d\n",i+1,iter);	
					//break;

					printf("Re-doing Nelder-Mead Optimization with modified constants alpha=%f/2=%f,beta=%f/2=%f,gamma=%f/2=%f\n",alp,alp/2.0,bet,bet/2.0,gamma,gamma/2.0);	
					memcpy(par_init,par[i],(size_t)cpar*sizeof(double));	
					nelder_mead_min_2(cpar, par_init, par_final, &fmin, neg_lhood_EM, &fail, abstol, reltol, Y_dat, alp/2.0, bet/2.0, gamma/2.0, trc, &fncnt, maxit); //Second attempt at NM optimization.
					printf("Second attempt: fail = %d, fncnt = %d, min value = %f\n",fail,fncnt,fmin);
					if (fail!=0){
						*nm_flag=1;
						printf("Second attempt at NM optimization failed for component = %d and at iteration = %d\n",i+1,iter);		
						break;
					}
				}
				memcpy(par[i],par_final,(size_t)cpar*sizeof(double));
				printf("Final MLE estimates of %d Parameters after Optimization in Iteration = %d and Component = %d\n",cpar,iter,i+1);
				printVector(par[i],&cpar); /* printVector() defined in <dataIO.h>. */			
				printf("\n");				
			}
			//Free Memory
			FREE_VECTOR(par_final);
			FREE_VECTOR(par_init);
			free(Y_dat);
			fflush(stdout);	
			return;
		}


		// Maximum Absolute Relative Parameter Convergence across all K components between successive iterations at the end of an EM algorithm iteration.
		// Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).	
		int pars_convergence(double **par_old, double **par_new, double tol, int rpar, int c, double *pi_old, double *pi_new)
			/* double **par_old =  Parameter Matrix of dimensions rpar-by-9 from previous iteration of EM algorithm. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
			   double **par_new = Parameter Matrix of dimensions rpar-by-9 from current iteration of EM algorithm. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
			   double tol = tolerance value.
			   int rpar = Number of Components.
			   int c = Number of Rows in Transposed Data Matrix of dimensions (c-by-n, where, n is sample size). In this case, c=3.
			   double *pi_old = Vector of length rpar of component probabilities pi_g from previous iteration of EM algorithm.
			   double *pi_new = Vector of length rpar of component probabilities pi_g from current iteration of EM algorithm. */
		{

			int result=0,ctr;
			double res_alpha[c], res_beta[c], res_rho[c], pi_diff;
			for (int j = 0;j<rpar;j++){
				ctr=0;
				for (int i = 0;i<c;i++){
					res_alpha[i] = fabs((par_new[j][ctr] - par_old[j][ctr])/par_old[j][ctr]);
					ctr++;
					res_beta[i] = fabs((par_new[j][ctr] - par_old[j][ctr])/par_old[j][ctr]);
					ctr++;
					res_rho[i] = fabs((par_new[j][6+i] - par_old[j][6+i])/par_old[j][6+i]);
				}
				pi_diff = fabs((pi_new[j] - pi_old[j])/pi_old[j]);
				//printf("group = %d, tol = %f, max_vec(res_alpha,&c) = %f, max_vec(res_beta,&c) = %f, max_vec(res_rho,&c) = %f, pi_diff = %f\n",j,tol,max_vec(res_alpha,&c),max_vec(res_beta,&c),max_vec(res_rho,&c),pi_diff); 
				if (max_vec(res_alpha,&c)<tol && max_vec(res_beta,&c)<tol && max_vec(res_rho,&c)<tol && pi_diff<tol){result+=1;}
			}
			printf("Out of %d, %d number of components satisfied parameter convergence\n",rpar,result);
			return ((result==rpar)?(1):(0));
		}




		/* This is the main function for the computation of EM algorithm, which monitors both E-step and M-step in every iteration, until convergence. Here, data is transposed: where rdata = col_data = 3; cdata = row_data = n (sample size). Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).*/
		void EM(double **data, int rdata, int cdata, double **par, int row_par,int col_par,double *pi,int prob_size,double **prob_matrix, char *str, int *ind)
			/* double **data = Input data of dimensions rdata-by-cdata.
			   int rdata = Number of rows in data. Here, rdata = 3.
			   int cdata = Number of columns in cdata. Here, cdata = n (Sample size).
			   double **par = Parameter Matrix of Initial values of dimensions row_par-by-col_par. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
			   int row_par = Number of components.
			   int col_par = Number of parameters in each component. Here, col_par = 9.
			   double *pi = prob_size-length vector of initial values of component probabilities.
			   int prob_size = Number of components = row_par.
			   double **prob_matrix = Weighted-probability matrix of dimensions cdata-by-row_par.
			   char *str = Filename of K-means MLE Initial values of Parameter matrix. Portion of this filename qill be used for creating output filename for EM results.
			   int *int = Pointer to 1d-array where cluster indicators from EM will be saved.*/
		{		
			clock_t begin = clock();
			int max_iter = 1000, status = 0, cnt=0; /*Previously, Here, max_iter=MAXITER = 100; defined in <constants.h>.*/
			double init_logLhood = 0.0, final_logLhood = 0.0, tol=1e-3; /*TOL = 1e-10 (default value), previous value: 1e-4,1e-3; TOL default value is defined in <constants.h>.*/
			//int *ind;
			//MAKE_VECTOR(ind, cdata);
			int nm_flag,pi_flag,obs_llhood_flag; // Flag for convergence status of Nelder-Mead algorithm in M-step (for fail=0 or not), flag for smaller values of pi, and flag for decrease in obs data llhood.
			double *pi_old, **par_old; // For pars_convergence()
			MAKE_VECTOR(pi_old,prob_size);
			MAKE_MATRIX(par_old,row_par,col_par);

			// Iterate EM algorithm until convergence.
			for (int iter = 0; iter < max_iter; iter++) {

				printf("Begin of Iteration = %d\n",iter+1);

				nm_flag=0;pi_flag=0;obs_llhood_flag=0;	

				init_logLhood = obs_lhood(data, rdata, cdata, par, row_par, pi); // Observed Data log-likelihood at the beginning of an iteration, which is equal to value obtained at the end of previous iteration, applicable for Transposed data 3xn.

				Copy_Matrix_Data(par, NULL, par_old, NULL, &row_par, &col_par); // Copy parameter matrix at the beginning of iteration for comparison with the updated parameters at the end of iteration. // pars_convergence()

				copyVector(&pi[0], &prob_size, 0, &pi_old[0], &prob_size, 0); // Copy pi vector at the beginning of iteration for comparison with the updated pi vector at the end of iteration. // pars_convergence() 

				// E-step
				pmat_func(data, rdata, cdata, par, row_par, pi, prob_matrix); // Updated E-step function. //prob_mat // For 3xn data
				printf("First %d Rows of the Probability Matrix after iteration = %d\n",10,iter+1);
				printMatrix_value(prob_matrix,&cdata,10,&row_par,0);
				printf("Last %d Rows of the Probability Matrix after iteration = %d\n",10,iter+1);
				printMatrix_value(prob_matrix,&cdata,10,&row_par,1);
				fflush(stdout);

				// M-step -1
				M_step_1_EM_new(prob_matrix, pi, cdata, row_par); // For computing \pi_g vector of component probabilities.
				printf("Probability of each component pi vector after iteration = %d\n",iter+1);
				printVector_value(pi,&prob_size);

				for (int i = 0;i<row_par;i++) {
					if (pi[i]<1e-6) {
						pi_flag = 1;
						break;
					}
				}
				if (pi_flag) {
					fprintf(stderr,"One of the pi_g component value < %f during iteration = %d\n",1e-6,iter+1);
					//break;
				}
				fflush(stdout);

				// M-step -2
				M_step_2_EM_new(data, rdata, cdata, par, row_par, col_par, prob_matrix, pi, iter+1, &nm_flag); // For computing parameter estimates using Nelder-Mead algorithm on transposed data (3xn).		
				printf("Display Estimated values of Parameter Matrix after Iteration = %d\n",iter+1);
				printMatrix(par,&row_par,row_par,&col_par,0); /* printMatrix() defined in <data_IO.h>.*/			
				if (nm_flag) {
					fprintf(stderr, "At least for one component, Nelder-Mead optimization did not converge with convergence code fail=0 at iteration = %d.\n",iter+1);
					//break;
				}
				fflush(stdout);

				final_logLhood = obs_lhood(data, rdata, cdata, par, row_par, pi); // Observed Data log-likelihood at the end of an iteration, after the completion of E-step and M-steps of a given iteration, applicable for Transposed data 3xn.

				// Maximum Absolute Relative Parameter Convergence between successive iterations.
				if (!status && pars_convergence(par_old, par, 1e-3, row_par, rdata, pi_old, pi)){
					status = 1;
					pmat_func(data, rdata, cdata, par, row_par, pi, prob_matrix);
					printf("EM Converged in terms of Parameter Convergence within Tolerance = %f\n",1e-3);
				} 

				printf("At the beginning of iteration = %d, Observed Data LogLikelihood  = %f\n",(iter+1),init_logLhood);
				printf("At the End of iteration = %d, Observed Data LogLikelihood  = %f\n",(iter+1),final_logLhood);
				printf("At the End of iteration = %d, Relative Convergence of Observed Data LogLikelihood  = %f\n",(iter+1),((final_logLhood-init_logLhood)/fabs(init_logLhood)));
				fflush(stdout);

				if (!status && (final_logLhood<init_logLhood || ((final_logLhood-init_logLhood)/fabs(init_logLhood))<0)) {
					obs_llhood_flag = 1;
					fprintf(stderr,"Either Observed data log-lhood=%f of iteration=%d is LESS than obs data llhood=%f of previous iteration, OR, Relative change of Observed data log-lhood is NEGATIVE ; hence, exiting final EM at the end of iteration = %d\n",final_logLhood, iter+1,init_logLhood,iter+1);
					cnt = iter+1;
					break;
				}

				// Check for convergence using relative convergence of observed-data log-likelihood functions.
				if (!status && (fabs((final_logLhood-init_logLhood)/init_logLhood)<tol)){
					status = 1;
					pmat_func(data, rdata, cdata, par, row_par, pi, prob_matrix); // Computation of Weighted probability-matrix values at the point of convergence, using the updated parameter estimates from M-step-2 from the final iteration.
					printf("EM Converged in terms of Observed Data log-likelihood within Tolerance = %f\n",tol);
				}

				cnt = iter+1;
				printf("End of Iteration = %d\n",cnt);
				fflush(stdout);
				if (status){break;}
			}

			// ********* Output Results ***********************
			int num_print_row = 10;
			char str1[100]; // Defining a character array of size 100 for storing new filenames.

			if (status && cnt<=max_iter && !obs_llhood_flag){
				printf("EM Algorithm CONVERGED within tolerance limit = %0.12f \n",tol);
				printf("Following are the Results from the Last Iteration at iteration number = %d\n",cnt);
				printf("First %d Rows of Responsibility or Probability Matrix\n",num_print_row);
				printMatrix_value(prob_matrix,&cdata,num_print_row,&row_par,0);
				printf("Last %d Rows of Responsibility or Probability Matrix\n",num_print_row);
				printMatrix_value(prob_matrix,&cdata,num_print_row,&row_par,1);
				printf("Parameter Matrix\n");
				printMatrix_value(par,&row_par,row_par,&col_par,0);
				printf("Pi vector\n");
				printVector_value(pi,&prob_size);
			} else {
				printf("EM Algorithm did NOT CONVERGE within tolerance limit = %0.12f or MAX Iteration Limit = %d Reached\n",tol,max_iter);
				printf("Following are the Results from the Last Iteration at Iteration number = %d\n",cnt);
				printf("First %d Rows of Responsibility or Probability Matrix\n",num_print_row);
				printMatrix_value(prob_matrix,&cdata,num_print_row,&row_par,0);
				printf("Last %d Rows of Responsibility or Probability Matrix\n",num_print_row);
				printMatrix_value(prob_matrix,&cdata,num_print_row,&row_par,1);
				printf("Parameter Matrix\n");
				printMatrix_value(par,&row_par,row_par,&col_par,0);
				printf("Pi vector\n");			
				printVector_value(pi,&prob_size); /* printVector_value() defined in <data_IO.h> */
			}				
			fflush(stdout);

			// Storing the Results from EM algorithm in output files.
			strcpy(str1,"");
			if (status && !obs_llhood_flag){
				if (strstr(str,"_Kmeans")){
					update_filename(str,"_Kmeans","EM_Pars_result.out",str1); // defined in <data_IO.h> file.
				} else {
					update_filename(str,".out","EM_Pars_result.out",str1);
				}
			} else {
				if (strstr(str,"_Kmeans")){
					update_filename(str,"_Kmeans","EM_non_convg_Pars_result.out",str1); // defined in <data_IO.h> file.
				} else {
					update_filename(str,".out","EM_non_convg_Pars_result.out",str1);
				}	
			}
			save_file_dbl_2D_data(str1, par, &row_par, &col_par); // defined in <data_IO.h> file.
			printf("Final EM Parameter Estimates are stored in file = <%s>\n",str1);


			strcpy(str1,"");
			if (status && !obs_llhood_flag){
				if (strstr(str,"_Kmeans")){
					update_filename(str,"_Kmeans","EM_Prob_Matrix.out",str1);
				} else {
					update_filename(str,".out","EM_Prob_Matrix.out",str1);
				}
			} else {
				if (strstr(str,"_Kmeans")){
					update_filename(str,"_Kmeans","EM_non_convg_Prob_Matrix.out",str1);
				} else {
					update_filename(str,".out","EM_non_convg_Prob_Matrix.out",str1);
				}	
			}
			save_file_dbl_2D_data_new(str1, prob_matrix, &cdata, &row_par); // defined in <data_IO.h> file.
			printf("Final EM Weighted Probability Matrix is stored in file = <%s>\n",str1);

			strcpy(str1,"");
			if (status && !obs_llhood_flag){
				if (strstr(str,"_Kmeans")){
					update_filename(str,"_Kmeans","EM_Prob_Component.out",str1);
				} else {
					update_filename(str,".out","EM_Prob_Component.out",str1);
				}
			} else {
				if (strstr(str,"_Kmeans")){
					update_filename(str,"_Kmeans","EM_non_convg_Prob_Component.out",str1);
				} else {
					update_filename(str,".out","EM_non_convg_Prob_Component.out",str1);
				}
			}
			save_file_1D_data_new(str1, (void *) pi, &prob_size, 'd'); // defined in <data_IO.h> file.
			printf("Final EM Component Probability Vector pi_g is stored in file = <%s>\n",str1);

			strcpy(str1,"");
			identify_cluster_EM(ind, prob_matrix, &cdata, &row_par);
			if (status && !obs_llhood_flag){
				if (strstr(str,"_Kmeans")){
					update_filename(str,"_Kmeans","EM_cluster_Indicators.out",str1);
				} else {
					update_filename(str,".out","EM_cluster_Indicators.out",str1);
				}
			} else {
				if (strstr(str,"_Kmeans")){
					update_filename(str,"_Kmeans","EM_non_convg_cluster_Indicators.out",str1);
				} else {
					update_filename(str,".out","EM_non_convg_cluster_Indicators.out",str1);
				}				
			}
			save_file_int_1D_data_EM(str1, ind, &cdata); // defined in <data_IO.h> file.
			printf("Final EM Cluster Indicators are stored in file = <%s>\n",str1);

			// Free Memory
			//FREE_VECTOR(ind);
			FREE_VECTOR(pi_old);
			FREE_MATRIX(par_old);
			fflush(stdout);

			clock_t end = clock();
			printf("\n Final EM algorithm function: total Execution Time in seconds = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);

			return;
		}

	
		/* This is the function for the computation of EM algorithm for random initial values, which monitors both E-step and M-step in every iteration, until convergence. Here, data is transposed: where rdata = col_data = 3; cdata = row_data = n (sample size). Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).*/
		void EM_inital_val(double **data, int rdata, int cdata, int row_par, int col_par, double **par, double **prob_matrix, double *pi, int *pi_flag, double *obs_llhood, int *NM_fail_flag, int *em_status_flag, int *obs_llhood_flag)
			/* double **data = Input data of dimensions rdata-by-cdata.
			   int rdata = Number of rows in data. Here, rdata = 3.
			   int cdata = Number of columns in cdata. Here, cdata = n (Sample size).
			   int row_par = Number of components.
			   int col_par = Number of parameters in each component. Here, col_par = 9.
			   double **par = Parameter Matrix of Initial values of dimensions row_par-by-col_par. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
			   double **prob_matrix = Weighted-probability matrix of dimensions cdata-by-row_par.
			   double *pi = prob_size-length vector of initial values of component probabilities.
			   int *pi_flag = Pointer to an int variable which checks if any \pi_g = 0 (pi_flag=1) or not (pi_flag=0), in any iteration.
			   double *obs_llhood = Pointer to a variable of double type to capture the observed data log-likelihood after the convergence of EM, if all restrictions are satisfied.
			   int *NM_fail_flag = Pointer to int variable for checking the Nelder-Mead optimization convergence code (if fail = 0, then, NM_fail_flag = 0, else NM_fail_flag=1.
			   int *em_status_flag = pointer to int variable for checking the successful convergence of EM algorithm for random initialization. 1 (true), 0 (failure).
			   int *obs_llhood_flag = pointer to int variable for checking the if observed data log-likelihood is increasing every iteration or not: value 0 (means increasing); value 1 (means, non-increasing).*/
		{		
			clock_t begin = clock();
			int max_iter = 10, status = 0, cnt=0; /*Here, max_iter = 10; Previously, max_iter = MAXITER = 100 (default value); defined in <constants.h>.*/
			double init_logLhood = 0.0, final_logLhood = 0.0, tol=1e-3; /*TOL = 1e-10 (default value), previous value: 1e-2, 1e-3; 1e-4; TOL default value is defined in <constants.h>.*/
			double *pi_old, **par_old; // For pars_convergence()
			MAKE_VECTOR(pi_old,row_par);
			MAKE_MATRIX(par_old,row_par,col_par);
			em_status_flag = &status;

			// Iterate EM algorithm until convergence.
			for (int iter = 0; iter < max_iter; iter++) {				

				init_logLhood = obs_lhood(data, rdata, cdata, par, row_par, pi); // Observed Data log-likelihood at the beginning of an iteration, which is equal to value obtained at the end of previous iteration, applicable for Transposed data 3xn.				

				Copy_Matrix_Data(par, NULL, par_old, NULL, &row_par, &col_par); // Copy parameter matrix at the beginning of iteration for comparison with the updated parameters at the end of iteration. // pars_convergence()

				copyVector(&pi[0], &row_par, 0, &pi_old[0], &row_par, 0); // Copy pi vector at the beginning of iteration for comparison with the updated pi vector at the end of iteration. // pars_convergence() 

				// Updated E-step function. 
				pmat_func(data, rdata, cdata, par, row_par, pi, prob_matrix); 

				// M-step -1
				M_step_1_EM_new(prob_matrix, pi, cdata, row_par); // For computing \pi_g vector of component probabilities.
				printf("Probability of each component pi vector after iteration = %d\n",iter+1);
				printVector_value(pi,&row_par);

				for (int i = 0;i<row_par;i++) {
					if (pi[i]<1e-6) {
						*pi_flag = 1;
						break;
					}
				}
				if (*pi_flag) {
					fprintf(stderr,"One of the pi_g component value < %f; hence, exiting EM for Random Initialization during iteration = %d\n",1e-6,iter+1);
					cnt = iter+1;
					break;
				}

				// M-step -2
				M_step_2_EM_init_val_new(data, rdata, cdata, par, row_par, col_par, prob_matrix, pi, iter+1, NM_fail_flag); // For computing parameter estimates using Nelder-Mead algorithm on transposed data (3xn).		
				printf("Display Estimated values of Parameter Matrix after Iteration = %d\n",iter+1);
				printMatrix(par,&row_par,row_par,&col_par,0); /* printMatrix() defined in <data_IO.h>.*/
				if (*NM_fail_flag) {
					fprintf(stderr, "At least for one component, Nelder-Mead optimization did not converge with convergence code fail=0 at iteration = %d. Hence, exiting M-step of EM for Random Initialization.\n",iter+1);
					cnt = iter+1;
					break;
				}

				final_logLhood = obs_lhood(data, rdata, cdata, par, row_par, pi); // Observed Data log-likelihood at the end of an iteration, after the completion of E-step and M-steps of a given iteration, applicable for Transposed data 3xn.

				// Maximum Absolute Relative Parameter Convergence between successive iterations.
				if (!status && pars_convergence(par_old, par, 1e-3, row_par, rdata, pi_old, pi)){
					status = 1;
					em_status_flag = &status;
					pmat_func(data, rdata, cdata, par, row_par, pi, prob_matrix);
					printf("EM for Random Initialization Converged in terms of Parameter Convergence within Tolerance = %f\n",1e-3);
				} 

				printf("At the beginning of iteration = %d, Observed Data LogLikelihood  = %f\n",(iter+1),init_logLhood);
				printf("At the End of iteration = %d, Observed Data LogLikelihood  = %f\n",(iter+1),final_logLhood);
				printf("At the End of iteration = %d, Relative Convergence of Observed Data LogLikelihood  = %f\n",(iter+1),((final_logLhood-init_logLhood)/fabs(init_logLhood)));

				if (!status && (final_logLhood<init_logLhood || ((final_logLhood-init_logLhood)/fabs(init_logLhood))<0)) {
					*obs_llhood_flag = 1;
					fprintf(stderr,"Observed data log-lhood=%f of iteration=%d is LESS than obs data llhood=%f of previous iteration OR Relative convergence of obs data llhood is negative; hence, exiting EM for Random Initialization at the end of iteration = %d\n",final_logLhood, iter+1,init_logLhood,iter+1);
					cnt = iter+1;
					break;
				}

				// Check for convergence using relative convergence of observed-data log-likelihood functions.
				if (!status && (fabs((final_logLhood-init_logLhood)/init_logLhood)<tol)){
					status = 1;
					em_status_flag = &status;
					pmat_func(data, rdata, cdata, par, row_par, pi, prob_matrix); // Computation of Weighted probability-matrix values at the point of convergence, using the updated parameter estimates from M-step-2 from the final iteration.
					printf("EM for Random Initialization Converged in terms of Observed Data log-likelihood within Tolerance = %f\n",tol);	
				}
				cnt = iter+1;				
				if (status){break;}
			}

			// ********* Output Results ***********************
			int num_print_row = 5;

			if ((*em_status_flag && !*pi_flag && !*obs_llhood_flag && !*NM_fail_flag) || (*em_status_flag && !*pi_flag && !*obs_llhood_flag)){
				printf("EM Algorithm CONVERGED within tolerance limit = %0.12f \n",tol);
				printf("Following are the Results from the Last Iteration at iteration number = %d\n",cnt);
				printf("First %d Rows of Responsibility or Probability Matrix\n",num_print_row);
				printMatrix_value(prob_matrix,&cdata,num_print_row,&row_par,0);
				printf("Last %d Rows of Responsibility or Probability Matrix\n",num_print_row);
				printMatrix_value(prob_matrix,&cdata,num_print_row,&row_par,1);
				printf("Parameter Matrix\n");
				printMatrix_value(par,&row_par,row_par,&col_par,0);
				printf("Pi vector\n");
				printVector_value(pi,&row_par);
				obs_llhood = &final_logLhood;

			} else if ((!*pi_flag && !*obs_llhood_flag && !*NM_fail_flag)){
				printf("All flags were correct (i.e. false), even though, EM Algorithm did NOT CONVERGE within tolerance limit = %0.12f and within MAX Limit = %d Reached\n",tol,max_iter);
				printf("Following are the Results from the Last Iteration at iteration number = %d\n",cnt);
				printf("First %d Rows of Responsibility or Probability Matrix\n",num_print_row);
				printMatrix_value(prob_matrix,&cdata,num_print_row,&row_par,0);
				printf("Last %d Rows of Responsibility or Probability Matrix\n",num_print_row);
				printMatrix_value(prob_matrix,&cdata,num_print_row,&row_par,1);
				printf("Parameter Matrix\n");
				printMatrix_value(par,&row_par,row_par,&col_par,0);
				printf("Pi vector\n");			
				printVector_value(pi,&row_par); /* printVector_value() defined in <data_IO.h> */
				obs_llhood = &final_logLhood;
			} else {
				printf("At least one of the flags were incorrect (i.e. true), and possibility that EM Algorithm did NOT CONVERGE within tolerance limit = %0.12f and within MAX Limit = %d Reached\n",tol,max_iter);
				printf("Following are the Results from the Last Iteration at iteration number = %d\n",cnt);
				printf("First %d Rows of Responsibility or Probability Matrix\n",num_print_row);
				printMatrix_value(prob_matrix,&cdata,num_print_row,&row_par,0);
				printf("Last %d Rows of Responsibility or Probability Matrix\n",num_print_row);
				printMatrix_value(prob_matrix,&cdata,num_print_row,&row_par,1);
				printf("Parameter Matrix\n");
				printMatrix_value(par,&row_par,row_par,&col_par,0);
				printf("Pi vector\n");			
				printVector_value(pi,&row_par); /* printVector_value() defined in <data_IO.h> */
				printf("In this case, observed data log-likelihood is resetted at ZERO.\n");
				*obs_llhood = 0;				
			}			
			fflush(stdout);
			//Free Memory
			FREE_VECTOR(pi_old);
			FREE_MATRIX(par_old);

			clock_t end = clock();
			printf("\n EM algorithm function, for Initial Values, total Execution Time in seconds = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);

			return;
		}		

		/* This function fetches randomly numbers from the pre-specified grid of values evenly distributed from 1 to 5 (both inclusive). This function selects numbers randomly for G*6 parameters for each sample at a time, in a distinct manner. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23). */
		void generateRandomValues(double grid[], int grid_len, double *random_marginal, int rand_marg_len)
			/* double grid[] = 1d-array of type double of grid values from 1 to 5.
			   int grid_len = length of grid[] array.
			   double *random_marginal = pointer to a 1d-array of type double for G*6 marginal parameters.
			   int rand_marg_len = Length of random_marginal array.*/
		{

			int index, rand_index[rand_marg_len], flag=0;

			for (int i = 0;i<rand_marg_len;i++){
				do {
					index = (0 + rand() / ( RAND_MAX / ((grid_len-1) - 0 + 1) + 1));	
					for (int j = 0;j<i;j++){
						if (rand_index[j]==index) {
							flag=1; 
							break;
						} else flag = 0;
					}
				} while (flag);
				rand_index[i] = index;
				random_marginal[i] = grid[index];
			}			
			return;
		}

		/* The following function initiates the Random Initialization Process for EM algorithm from the main function. Once approiate initial values are obtained for final EM, control shifts to main function. Here, data is of transposed dimensions i.e. rdata = 3, cdata = n (3xn); Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).*/
		void getInitialValues(double **data, int rdata, int cdata, double **par, int rpar, int cpar, double *pi, double grid[], int grid_len)
			/* double **data = Pointer-to-pointer of type double denoting 2d-array of transposed data of dimensions (rdata-by-cdata).
			   int rdata = Row dimension of **data.
			   int cdata = Column dimension of **data.
			   double **par = Pointer-to-pointer of type double denoting 2d-array of Component-parameters of dimensions rpar-by-cpar. Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
			   int rpar = Number of components.
			   int cpar = Number of parameters.
			   double *pi = Pointer to a 1d-array of type double denoting component-probability vector.
			   double grid[] = 1d-array of type double denoting grid vector of values from 1 to 5.
			   int grid_len = Length of grid[] array.*/

		{
			clock_t begin=clock();
			int num_samples = 100;
			double obs_llhood_samples[num_samples];
			double rand_sample_marginal[num_samples][rpar*(cpar-3)];
			double **rand_par;
			MAKE_MATRIX(rand_par,rpar,cpar);
			int pi_g_flag, em_status_flag, NM_fail_flag, obs_llhood_flag, flag;
			double rand_par_EM[num_samples][rpar*cpar];
			int max_index=-1;
			double pi_em[rpar];
			double sample_pi[num_samples][rpar];
			double **pmat;
			MAKE_MATRIX(pmat,cdata,rpar);
			int count=0;

			srand(time(NULL));

			for (int i = 0;i<num_samples;i++){

				printf("\nBegin Random Initialization process for Sample Number = %d\n",i+1); 

				generateRandomValues(grid, grid_len, &rand_sample_marginal[i][0], rpar*(cpar-3)); // Call to function to randomly select distinct values from grid for all components in a sample.				

				for (int j = 0; j<rpar; j++) {
					for (int k = 0; k<cpar; k++) {
						rand_par[j][k] = (k<6) ? (rand_sample_marginal[i][(cpar-3)*j+k]) : (0);
					}
				}
				pi_g_flag = 0;
				em_status_flag = 0;
				NM_fail_flag = 0;
				obs_llhood_flag = 0;
				flag = 0;

				printf("Random initial values in case of sample number = %d for short-run EM\n",i+1);
				printMatrix(rand_par,&rpar,rpar,&cpar,0);
				memcpy(&pi_em[0],&pi[0],(size_t)rpar * sizeof(double));

				EM_inital_val(data, rdata, cdata, rpar, cpar, rand_par, pmat, pi_em, &pi_g_flag, &obs_llhood_samples[i], &NM_fail_flag, &em_status_flag, &obs_llhood_flag); // Call to EM algorithm for short run for each sample.

				// If EM for short run converged within tolerance, with no \pi_g = 0 and NM fail flag = 0, and obs data llhood flag = 0, throughout, then, save the results of parameters and pi from EM short-run for the current sample (i). 
				if ((!pi_g_flag && !obs_llhood_flag && em_status_flag && !NM_fail_flag) || (!pi_g_flag && !obs_llhood_flag && !NM_fail_flag)){
					for (int j = 0; j<rpar; j++) {
						for (int k = 0; k<cpar; k++) {
							rand_par_EM[i][cpar*j+k] = rand_par[j][k];
						}
						sample_pi[i][j] = pi_em[j];
					}
					count++;
					flag = 1;					
				}		
				printf("\nEnd of Random Initialization process for Sample Number = %d, with Success flag (0:false;1:true) = %d\n",i+1,flag);
				fflush(stdout);	
			}

			printf("Vector of Observed Data-log-likelihood from converged short-run EMs across %d repetitions or samples.\n",num_samples);
			printVector(&obs_llhood_samples[0],&num_samples);
			printf("EM for short-runs for Random Initialization converged successfully %d out of %d repetitions.\n",count,num_samples);

			printf("Maximum of Observed Data log-likelihood across %d samples = %f\n",num_samples, max_ind_EM(&obs_llhood_samples[0],&num_samples)); // Find the Maximum of Obtained Observed Data log-likelihood across all samples.

			index_max_vector(&max_index, obs_llhood_samples, num_samples); // Find the index of the maximum observed data log-likelihood.

			// Corresponding to maximum index obtain the stored parameter values and pi-component vector from EM short-run, and these values will serve as the initial values for the final EM. 
			for (int j = 0; j<rpar; j++) {
				for (int k = 0; k<cpar; k++) {
					par[j][k] = rand_par_EM[max_index][(cpar)*j+k];
				}
				pi[j] = sample_pi[max_index][j];
			}

			//Free Memory
			FREE_MATRIX(rand_par);
			FREE_MATRIX(pmat);
			clock_t end = clock();
			printf("\n For Random Initialization function getInitialValues total Execution Time in seconds = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);
			fflush(stdout);
			return;
		}



		// Main Function
		/* The main EM function have 2 parts depending on the correct number of command-line arguments provided; if seven such arguments are provided, the first part will be activated where it will assume K-means MLE initial pars and initial pi vector provided along with data; And, if only data argument is provided (i.e. only 3 arguments are provided), then, the second part which includes random initialization process via short-EM runs,followed by the final EM call. */
		/*int main(int argc, char *argv[]){
			clock_t begin=clock();

			if (argc != 5 && argc != 7) {
				fprintf(stderr, "Error: Incorrect number of arguments provided. Correct Usage: [(option 1:) %s -d <Data File> -k <k-means Cluster Partition MLE Parameter Estimates Output File> -p <K-means Component Probability Output File>] OR [(option 2:) %s -d <Data File> -g <number of components>]\n", argv[0], argv[0]);
				fflush(stdout);
				return EXIT_FAILURE;
			} // End of part where WRONG number of command-line arguments provided as input.  
			else {

				char *kmeansMLE_file = NULL;
				char *data_file = NULL;
				char *kmeansProb_file = NULL;
				int num_comp = 0;

				for (int i = 0; i < (argc); i++) {
					if (strcmp(argv[i], "-d") == 0) {
						if ((i+1)<argc){data_file = argv[i + 1];}
					} else if (strcmp(argv[i], "-g") == 0) {
						if ((i+1)<argc){num_comp = atoi(argv[i + 1]);}
					} else if (strcmp(argv[i], "-k") == 0) {
						if ((i+1)<argc){kmeansMLE_file = argv[i + 1];}
					} else if (strcmp(argv[i], "-p") == 0) {
						if ((i+1)<argc){kmeansProb_file = argv[i + 1];}
					}
				}
				if (kmeansMLE_file && data_file && kmeansProb_file) {
					int row_data = 0,col_data = 0, row_kmeans_par_init=0,col_kmeans_par_init=0, row_prob=0,col_prob=0, n_comp=0, n_pam = NPAM; / * G (# components) and NPAM (Number of parameters) are defined in <constants.h> file; G=16 and NPAM=9 * / // n_comp=G

					checkDim_file(kmeansMLE_file, &row_kmeans_par_init, &col_kmeans_par_init);// checkDim_file defined in <data_IO.h> file.
					checkDim_file(data_file, &row_data, &col_data);
					checkDim_file(kmeansProb_file, &row_prob, &col_prob);

					printf("Dimensions of Input Data File: Rows = %d, Columns = %d\n",row_data,col_data);
					printf("Dimensions of Input K-means Parameter MLE Estimates File: Rows = %d, Columns = %d\n",row_kmeans_par_init,col_kmeans_par_init);
					printf("Dimensions of Input Kmeans Component Probability Values File: Rows = %d, Columns = %d\n",row_prob,col_prob);
					n_comp = row_kmeans_par_init;
					printf("Number of components = %d\n",n_comp);
					fflush(stdout);
					/ * Constant P is defined in <constants.h> where P = Number of Columns = 3 (in this case).* /
					if (col_data != P){
						fprintf(stderr, "Wrong Data_File <%s> argument provided.\n",data_file);
						return EXIT_FAILURE;
					}else if (col_kmeans_par_init != n_pam || row_kmeans_par_init != col_prob){
						fprintf(stderr, "Wrong K-means MLE Parameter Estimates Output File <%s> argument provided.\n",kmeansMLE_file);
						return EXIT_FAILURE;
					} else if (!(chk_Prob_file(kmeansProb_file, row_prob, col_prob, n_comp, row_kmeans_par_init))){
						fprintf(stderr, "Wrong K-means Component Probability Output File <%s> argument provided.\n",kmeansProb_file);
						return EXIT_FAILURE;
					} else {
						printf("EM algorithm commences where initial values obtained through K-means MLE.\n");
						int prob_size;	
						double *pi;
						if (row_prob==1 && (col_prob==n_comp ||	col_prob==row_kmeans_par_init)){
							prob_size = col_prob;					
						}else if (col_prob==1 && (row_prob==n_comp ||	row_prob==row_kmeans_par_init)){
							prob_size = row_prob;
						}else {
							prob_size = n_comp;
						}
						MAKE_VECTOR(pi, prob_size); // MAKE_VECTOR defined in <array_MLE3D.h> file.
						createVector_file(kmeansProb_file, pi,prob_size); // createVector_file defined in this source file, below.
						printf("Initial Component Probability Vector \"pi\"\n");
						printVector(pi,&prob_size); // printVector() defined in <data_IO.h>.

						double **data, **par, **prob_matrix;				

						MAKE_MATRIX(data, col_data, row_data); // Transposed Dimensions: dxn d=3,n(sample size), here.
						// ***** Code snippet extracted from Prof. Maitra's source file <mainfindMLEGCK3D.c>
						FILE *fin;
						fin = fopen(data_file,"r");
						fscanf(fin, "%*[^\n]");
						fscanf(fin,"%*c");
						for (int i = 0; i < row_data; i++){
							for (int j = 0; j < col_data; j++){
								fscanf(fin, "%lf,", &data[j][i]); //3xn dimension
							}
						}
						fclose(fin);
						printf("Done reading in the data\n");
						// *********
						printf("First few columns (100) of Transposed Data of dimensions = (%dx%d)\n",col_data,row_data);
						printMatrix_col(data, col_data, 100, row_data, 0);
						printf("Last few columns (100) of Transposed Data of dimensions = (%dx%d)\n",col_data,row_data);
						printMatrix_col(data, col_data, 100, row_data, 1); //printMatrix_col() defined in <data_IO.h>

						// Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
						MAKE_MATRIX(par, row_kmeans_par_init, col_kmeans_par_init);
						createMatrix_file(kmeansMLE_file,par,&row_kmeans_par_init, &col_kmeans_par_init);//createMatrix_file defined in <data_IO.h>            		
						printf("Initial Parameter Values Matrix for EM algorithm\n");
						printMatrix(par,&row_kmeans_par_init, row_kmeans_par_init ,&col_kmeans_par_init,0); //printMatrix() defined in <data_IO.h>

						MAKE_MATRIX(prob_matrix, row_data, row_kmeans_par_init); // MAKE_MATRIX defined in <array_MLE3D.h>
						init_2D_array(prob_matrix, &row_data, &row_kmeans_par_init); // init_2D_array() defined in <data_IO.h>
						fflush(stdout);

						EM(data, col_data, row_data, par, row_kmeans_par_init,col_kmeans_par_init, pi, prob_size, prob_matrix,kmeansMLE_file); // Call to EM algorithm main Function with data dimension transposed: trans_row = col_data = 3, trans_col= row_data = n (sample size).

						// Free Memory:
						FREE_MATRIX(prob_matrix); // FREE_MATRIX defined in <array_MLE3D.h> file.
						FREE_MATRIX(par);
						FREE_MATRIX(data);
						FREE_VECTOR(pi); // FREE_VECTOR defined in <array_MLE3D.h> file.
						fflush(stdout);
					}			
				} // End of part requiring input from K-means MLE input files.
				else if (data_file && num_comp && !kmeansMLE_file && !kmeansProb_file){
					// Update from Sep 3-4, 2025.

					int row_data = 0,col_data = 0, n_comp=num_comp, n_pam = NPAM; / * Previously, n_comp=G; G (# components) and NPAM (Number of parameters) are defined in <constants.h> file; G=16 and NPAM=9 * /

					checkDim_file(data_file, &row_data, &col_data); // checkDim_file defined in <data_IO.h> file.

					printf("Dimensions of Input Data File: Rows = %d, Columns = %d\n",row_data,col_data);
					fflush(stdout);

					/ * Constant P is defined in <constants.h> where P = Number of Columns = 3 (in this case).* /
					if (col_data != P){
						fprintf(stderr, "Wrong Data_File <%s> argument provided.\n",data_file);
						fflush(stdout);
						return EXIT_FAILURE;
					} else if (n_comp<=0){
						fprintf(stderr, "Wrong Number of Components=%d as input; Correct usage: Integer Number of components strictly positive.\n",n_comp);
						fflush(stdout);
						return EXIT_FAILURE;
					} else {
						printf("EM algorithm where initial values obtained through random initialization process.\n");
						//fprintf(stdout, "Following the procedure of Random Initialization Process for EM algorithm.\n");
						fflush(stdout);

						int grid_length = 501; // Length of Uniform Grid vector from 1 to 6.
						double grid_array[grid_length], grid_min = 1, grid_max = 6;
						double step_size = 	(grid_max-grid_min)/(grid_length-1);
						for (int i = 0; i<grid_length; i++)
							grid_array[i] = grid_min + (i)*step_size;
						double *pi;
						MAKE_VECTOR(pi, n_comp); // MAKE_VECTOR defined in <array_MLE3D.h> file.
						for (int i = 0;i<n_comp;i++)
							pi[i] = 1.0/n_comp;

						double **data, **par, **prob_matrix;				

						MAKE_MATRIX(data, col_data, row_data); // Transposed Dimensions: dxn d=3,n(sample size), here.
						// ***** Code snippet extracted from Prof. Maitra's source file <mainfindMLEGCK3D.c>
						FILE *fin;
						fin = fopen(data_file,"r");
						fscanf(fin, "%*[^\n]");
						fscanf(fin,"%*c");
						for (int i = 0; i < row_data; i++){
							for (int j = 0; j < col_data; j++){
								fscanf(fin, "%lf,", &data[j][i]); //3xn dimension
							}
						}
						fclose(fin);
						printf("Done reading in the data\n");
						// *********	
						printf("First few columns (100) of Transposed Data of dimensions = (%dx%d)\n",col_data,row_data);
						printMatrix_col(data, col_data, 100, row_data, 0);
						fflush(stdout);
						printf("Last few columns (100) of Transposed Data of dimensions = (%dx%d)\n",col_data,row_data);
						printMatrix_col(data, col_data, 100, row_data, 1); //printMatrix_col() defined in <data_IO.h>
						fflush(stdout);

						// Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).
						MAKE_MATRIX(par, n_comp, n_pam);

						MAKE_MATRIX(prob_matrix, row_data, n_comp); // MAKE_MATRIX defined in <array_MLE3D.h>
						init_2D_array(prob_matrix, &row_data, &n_comp); // init_2D_array() defined in <data_IO.h>

						printf("Initial Component Probability Vector pi_g for Random Initialization Process\n");
						printVector(pi,&n_comp);
						fflush(stdout);
						printf("Grid Vector of %d values from %f to %f used for generation of random initial values\n",grid_length, grid_min, grid_max);
						printVector(grid_array,&grid_length);
						fflush(stdout);

						getInitialValues(data, col_data, row_data, par, n_comp, n_pam, pi, grid_array, grid_length);

						// Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23).	
						printf("Initial Parameter Values Matrix obtained through random Initialization Process for final EM algorithm.\n");
						printMatrix(par,&n_comp, n_comp ,&n_pam,0); //printMatrix() defined in <data_IO.h>
						fflush(stdout);

						printf("Initial Component Probability Vector obtained through random Initialization Process for final EM algorithm.\n");
						printVector(pi,&n_comp);
						fflush(stdout);

						char str1[100]; // Defining a character array of size 100 for storing new filenames.
						char str2[50]; // For appending _K_<k-value>_<remaining string> to resulting filename.
						char str3[20]; // For adding component number to string.

						if (strstr(data_file,".txt")){
							update_filename(data_file,".txt","EM_Initial_Pars_result.out",str1); // defined in <data_IO.h> file.
						} else if (strstr(data_file,".out")){
							strcpy(str1,"");
							if (contains_K_number(data_file))
								update_filename(data_file,".out","EM_Initial_Pars_result.out",str1);
							else {
								strcpy(str2,"");
								strcat(str2,"K_");
								snprintf(str3,sizeof(str3),"%d",n_comp);
								strcat(str2,str3);
								strcat(str2,"_EM_Initial_Pars_result.out");
								update_filename(data_file,".out",str2,str1);
							}
						} else {
							strcpy(str1,"");
							if (contains_K_number(data_file))
								update_filename(data_file,NULL,"EM_Initial_Pars_result.out",str1);
							else {
								strcpy(str2,"");
								strcat(str2,"K_");
								snprintf(str3,sizeof(str3),"%d",n_comp);
								strcat(str2,str3);
								strcat(str2,"_EM_Initial_Pars_result.out");
								update_filename(data_file,NULL,str2,str1); // defined in <data_IO.h> file.
							}
						}
						save_file_dbl_2D_data(str1, par, &n_comp, &n_pam); // defined in <data_IO.h> file.
						printf("Initial Parameter values for final EM obtained through Random Initialization Process is saved in file = %s\n",str1);

						strcpy(str1,"");
						if (strstr(data_file,".txt")){
							update_filename(data_file,".txt","EM_Initial_Prob_Component.out",str1);
						} else if (strstr(data_file,".out")){
							strcpy(str1,"");
							if (contains_K_number(data_file))
								update_filename(data_file,".out","EM_Initial_Prob_Component.out",str1);
							else {
								strcpy(str2,"");
								strcat(str2,"K_");
								snprintf(str3,sizeof(str3),"%d",n_comp);
								strcat(str2,str3);
								strcat(str2,"_EM_Initial_Prob_Component.out");
								update_filename(data_file,".out",str2,str1);								
							}
						} else {
							strcpy(str1,"");
							if (contains_K_number(data_file))
								update_filename(data_file,NULL,"EM_Initial_Prob_Component.out",str1);
							else {
								strcpy(str2,"");
								strcat(str2,"K_");
								snprintf(str3,sizeof(str3),"%d",n_comp);
								strcat(str2,str3);
								strcat(str2,"_EM_Initial_Prob_Component.out");
								update_filename(data_file,".out",str2,str1);								
							}
						}		
						save_file_1D_data_new(str1, (void *) pi, &n_comp, 'd'); // defined in <data_IO.h> file.
						printf("Initial Pi_g values for final EM obtained through Random Initialization Process is saved in file = %s\n",str1);
						fflush(stdout);

						EM(data, col_data, row_data, par, n_comp,n_pam, pi,n_comp, prob_matrix,data_file); // Call to final EM algorithm main Function with data dimension transposed: trans_row = col_data = 3, trans_col= row_data = n (sample size).

						// Free Memory:
						FREE_MATRIX(prob_matrix); // FREE_MATRIX defined in <array_MLE3D.h> file.
						FREE_MATRIX(par);
						FREE_MATRIX(data);
						FREE_VECTOR(pi); // FREE_VECTOR defined in <array_MLE3D.h> file.
						fflush(stdout);

					}					

				} // End of part of where input to EM algo is via Random Initialization Process. 
				else {
					fprintf(stderr, "Invalid arguments provided.\n");
					return EXIT_FAILURE;
				}
				// ******** Reset any pointers declared initially to NULL.**********
				kmeansMLE_file = NULL;
				data_file = NULL;
				kmeansProb_file = NULL;

				// ********************************************
			} // End of part where correct number of command-line arguments provided as input. 


			clock_t end = clock();
			printf("\n Total Execution Time of the code for EM algorithm for Parameter Estimation, in seconds = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);

			return EXIT_SUCCESS;
		}*/
		
		/* Helper function to find maximum of a vector. */	
		double max_vec(double *vec, int *size){
			double max = vec[0];
			for (int i = 1;i<(*size);i++){
				if (vec[i]>max){
					max = vec[i];
				}
			}
			return max;
		}

		/* Helper function to identify the maximum of a vector of probability or numerical values and return that maximum value. */
		double max_ind_EM(double *arr, int *size){
			double max=arr[0];
			for (int i = 1;i<(*size);i++){
				if (arr[i]>max){max=arr[i];}
			}
			return max;
		}

		/* Helper function to find the first occurrence of the maximum of vector or 1D-array of type double. */
		void index_max_vector(int *ind, double *pmat, int p_length){
			double m=0.0;
			m = max_ind_EM(pmat,&p_length);
			for (int j = 0;j<(p_length);j++){
				if (pmat[j]==m){
					*ind = j;
					break;
				}
			}
			return;
		}

		/* Helper function to identify the cluster indicator from each row of Weighted Probability Matrix after the end of EM algroithm. This function will capture the first occurrence of a maximum value.*/
		void identify_cluster_EM(int *ind, double **pmat, int *p_row, int *p_col){
			double m=0.0;
			for (int i = 0;i<(*p_row);i++){
				m = max_ind_EM(pmat[i],p_col);
				for (int j = 0;j<(*p_col);j++){
					if (pmat[i][j]==m){
						ind[i] = j;
						break;
					}
				}
			}
			return;
		}

		/* Helper function to save cluster indicators into an output file from the Weighted-probability matrix values, at the conclusion of the EM algorithm.*/
		void save_file_int_1D_data_EM(const char *str, int *arr, int *size){
			FILE *fp = fopen(str,"w");
			if (fp==NULL){
				fprintf(stderr, "Error opening file %s:\n", str);
				return;
			}
			for (int i = 0;i<(*size);i++){
				fprintf(fp,"%d\n",arr[i]);
			}
			fclose(fp);
			return;
		}


		/* Helper function to read a data file having a row of numerical values (component probabilities, in this case), and storing it in a 1d-array of type double.*/
		void createVector_file(char *str, double *arr,int size){
			if (size<=0 || arr==NULL || str==NULL){
				fprintf(stderr,"Invalid arguments to createVector_file function.\n");
				return;
			} else {
				FILE *fp = fopen(str,"r");
				if (!fp){
					fprintf(stderr,"Error opening File <%s> \n",str);
					return;
				}
				char line[MAX_LINE_LENGTH], *token = NULL;;
				int b = 0, count=0;
				double num;
				while (fgets(line, sizeof(line), fp)){
					//count = 0;
					token = strtok(line," ,;\t\n");                                                                      
					while (token!=NULL){
						b = sscanf(token,"%lf",&num);
						if (b>0 && count<size && num>=0 && num<=1){
							//printf("%f %d\n",d1,count);
							arr[count]= num;
							count++;
						}
						token = strtok(NULL," ,;\t\n");
						if (count==size){break;}   
					}
					//if (stat){break;}
				}
				fclose(fp);	
				return;
			}
		}

		/* Helper function to check the accuracy of the file containing the initial values for component probabilities.*/
		int chk_Prob_file(char *str, int row_prob, int col_prob, int ncomp, int row_par_init){
			int result=0;

			if (((row_prob==1) && (col_prob!=ncomp || col_prob!=row_par_init)) || ((row_prob!=ncomp || row_prob!=row_par_init) && (col_prob==1))){
				printf("result = %d, row_prob = %d, col_prob=%d,ncomp=%d,row_par_init=%d\n",result,row_prob,col_prob,ncomp,row_par_init);
				return result;
			} else {

				FILE *fp = fopen(str,"r");
				if (!fp){
					fprintf(stderr,"Error opening File <%s> \n",str);
					return EXIT_FAILURE;
				}
				char line[MAX_LINE_LENGTH], *token = NULL;;
				int b = 0, count,grp;
				double num,sum=0;
				if ((row_prob==1 && (col_prob==ncomp || col_prob==row_par_init))){
					grp = col_prob;
				} else if (((row_prob==ncomp || row_prob==row_par_init) && col_prob==1)){
					grp = row_prob;
				} else {
					grp = ncomp;
				}
				while (fgets(line, sizeof(line), fp)){
					count = 0;
					token = strtok(line," ,;\t\n");                                                                      
					while (token!=NULL){
						b = sscanf(token,"%lf",&num);
						if (b>0 && count<grp && num>=0 && num<=1){
							//printf("%f %d\n",d1,count);
							sum += num;
							count++;
						}
						token = strtok(NULL," ,;\t\n");
						if (count==grp){break;}   
					}
					//if (stat){break;}
				}
				fclose(fp);

				if (sum==1 || round(sum)==1){
					result = 1;
				}
				printf("sum = %f, result = %d, row_prob = %d, col_prob=%d\n",sum,result,row_prob,col_prob);

				return result;
			}
		}
