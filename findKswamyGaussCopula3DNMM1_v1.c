#include "findKswamyGaussCopula3DNMM1_v1.h"
#include "Kumaraswamy_sep25.h"
#include <math.h>
#include <stddef.h>
#include <stdio.h>

double correlation(double *x, double *y, unsigned int n) {
	double mx = 0, my = 0, sx = 0, sy = 0, r = 0;

	for (unsigned int i = 0; i < n; i++) {
		mx += x[i];
		my += y[i];
	}
	mx /= n;
	my /= n;

	for (unsigned int i = 0; i < n; i++) {
		sx += SQ(x[i] - mx);
		sy += SQ(y[i] - my);
		r += (x[i] - mx) * (y[i] - my);
	}
	if ((MIN(sx, sy) == 0) && (MAX(sx, sy) == 0)) {
		return 1;
	} else {
		if ((MIN(sx, sy) == 0) && (MAX(sx, sy) > 0)) {
			return 0;
		} else {
			return r / sqrt(sx * sy);
		}
	}
}

double detcorr3mat(double rho12, double rho13, double rho23) {
	/*  printf("rho12 = %f, rho13 = %f, rho23 = %f\n", rho12, rho13, rho23);*/

	return (1 - SQ(rho23)) + rho12 * (rho13 * rho23 - rho12) +
		rho13 * (rho12 * rho23 - rho13);
}

void invcorr3matminusI(double pinvmat[], double rho12, double rho13,
		       double rho23, double detcorr) {
	/* Note pinvmat is a 3x3 matrix in upper triangular packed format,
	 * therefore has 6 entries*/

	double invdet = 1 / detcorr;

	pinvmat[0] = (1 - SQ(rho23)) * invdet - 1;
	pinvmat[3] = (rho13 * rho23 - rho12) * invdet;
	pinvmat[4] = (rho12 * rho23 - rho13) * invdet;
	pinvmat[1] = (1 - SQ(rho13)) * invdet - 1;
	pinvmat[5] = (rho12 * rho13 - rho23) * invdet;
	pinvmat[2] = (1 - SQ(rho12)) * invdet - 1;

	/*
	   R11 <- (1 - rho23^2) * invdet
	   R12 <- (rho13 * rho23 - rho12) * invdet
	   R13 <- (rho12 * rho23 - rho13) * invdet
	   R22 <- (1 - rho13^2) * invdet
	   R23 <- (rho12 * rho13 - rho23) * invdet
	   R33 <- (1 - rho12^2) * invdet
	   */
}

double llhd3DKumaraswamyGaussiancopulas(double alphas[], double betas[],
					double rhos[], double **X,
					unsigned int n) {
	/* X is a 3 x n matrix (makes it easier to pass pointers)
	 * alphas, betas and rhos are trivariate vectors
	 * invcorrminusI is 6-variate vector storing R^-1 - I in packed
	 * upper-triangular format
	 * */

	double llhd = 0;
	double detcorr = detcorr3mat(rhos[0], rhos[1], rhos[2]);
	double /*Z[3][n],*/ invcorrminusI[6];
	double **Z;
	double ZtZ[] = {0, 0, 0, 0, 0, 0}; /* stores Z'Z in upper-triangular format */
	double traceofinvcorrminusIxZtZ = 0;

	MAKE_MATRIX(Z, 3, n);

	/*
	   printf("Asking for %zu bytes.\n", 3*n*sizeof(double));
	   exit(0);
	   */

	if (detcorr <= 0) {
		printf("correlation matrix with determinant = %f is singular\n", detcorr);
		return -INFINITY;
	}

	/* the copula part of the likelihood function is calculated first */

	invcorr3matminusI(invcorrminusI, rhos[0], rhos[1], rhos[2], detcorr);

	for (unsigned int i = 0; i < 3; i++)
		for (unsigned int j = 0; j < n; j++)
			Z[i][j] =
				r8_normal_01_cdf_inverse(pKumaraswamy(X[i][j], alphas[i], betas[i]));

	for (unsigned int i = 0; i < n; i++) {
		ZtZ[0] += SQ(Z[0][i]);
		ZtZ[1] += SQ(Z[1][i]);
		ZtZ[2] += SQ(Z[2][i]);
		ZtZ[3] += Z[0][i] * Z[1][i];
		ZtZ[4] += Z[0][i] * Z[2][i];
		ZtZ[5] += Z[1][i] * Z[2][i];
	}

	for (unsigned int i = 0; i < 6; i++) {
		traceofinvcorrminusIxZtZ += ZtZ[i] * invcorrminusI[i];
		if (i > 2)
			traceofinvcorrminusIxZtZ += ZtZ[i] * invcorrminusI[i];
	}

	llhd -= n * log(detcorr) / 2 + traceofinvcorrminusIxZtZ / 2;

	for (unsigned int i = 0; i < 3; i++)
		llhd += lKumaraswamy(n, X[i], alphas[i], betas[i]);

	FREE_MATRIX(Z);

	return llhd;
}

static inline double log_marg_median(double alpha, double beta){
	return ((1/alpha)*log(1-pow(2,-1/beta)));
}

static inline double marg_sd(double alpha, double beta){
	return (sqrt(exp(Kumaraswamy_logmoment(alpha,beta,2)) - pow(exp(Kumaraswamy_logmoment(alpha,beta,1)),2)));
}


double sample_logmoment(double *x, int n, int m) {
	/* only for m = 1 or 2 */
	double sum = 0;
	for (unsigned int i = 0; i < (unsigned int)n; i++)
		if (m == 1)
			sum += x[i];
		else
			sum += SQ(x[i]);
	sum /= n;
	return log(sum);
}

double diffMOMKumaraswamy(int p, double *theta, void *ext) {
	Real1DData *xx;
	double val;
	//if (MIN(theta[0], theta[1]) <= 1)
	if (MIN(theta[0], theta[1]) < 2)	
		val = INFINITY;
	else {
		xx = ext;
		val = SQ(Kumaraswamy_logmoment(theta[0], theta[1], 1) -
			 sample_logmoment(xx->X, xx->n, 1)) +
			fabs((Kumaraswamy_logmoment(theta[0], theta[1], 2))-sample_logmoment(
											     xx->X, xx->n, 2));
	} /* need to keep orders the same */
	return val;
}

double negllhdKumaraswamy(int p, double *theta, void *ext) {
	/* helper function, calls neglKumaraswamy for 1D llhd of Kumaraswamy data
	*/
	Real1DData *xx;
	double val;

	//if (MIN(theta[0], theta[1] <= 1) || MAX(theta[0], theta[1]) > 10)
	if (MIN(theta[0], theta[1] < 2) || MAX(theta[0], theta[1]) > 10)	
		val = INFINITY;
	else {
		xx = ext;

		val = neglKumaraswamy(theta, xx->X, xx->n);

		/*  printf("%f %f %f\n", theta[0], theta[1], val);*/
	}
	return val;
}

double negllhdKswamyGaussCopula3D(int p, double *theta, void *ext) {
	/* helper function, calls -llhd3DKumaraswamyGaussiancopulas for llhd of 3D
	   data with Kumaraswamy marginals and Gaussian copula structure.
	   */

	Real3DData *xx;

	double val = 0, alphas[3], betas[3], corrs[3];
	unsigned int k = 0, l = 0;

	xx = ext;

	for (unsigned int i = 0; i < 3; i++) {
		alphas[i] = theta[k++];
		betas[i] = theta[k++];
	}

	for (unsigned int i = 0; i < 3; i++)
		corrs[i] = theta[k++];

	while (l < 3) {
		//if ((fabs(Kumaraswamy_logmoment(alphas[l],betas[l],1)-log_marg_median(alphas[l],betas[l]))>1e-4) || marg_sd(alphas[l],betas[l])>5e-2 || (fabs(corrs[l]) > 0.99)) {
		// if ((fabs(Kumaraswamy_logmoment(alphas[l],betas[l],1)-log_marg_median(alphas[l],betas[l]))>1e-4) || (fabs(corrs[l]) > 0.99)) {
		//if ((MIN(alphas[l], betas[l]) <= 1e-5) || (fabs(corrs[l]) > 0.99)) {
		//if ((MIN(alphas[l], betas[l]) <= 1) || (fabs(corrs[l]) > 0.90)) {
		if ((MIN(alphas[l], betas[l]) < 2) || (fabs(corrs[l]) > 0.90)) {	
			val = INFINITY;
			break;
		}
		l++;
	}

	if (isfinite(val)) {
		if (detcorr3mat(corrs[0], corrs[1], corrs[2]) < 1e-5) {
			/*      printf("detcorr3mat = %f \n", detcorr3mat(corrs[0], corrs[1],
			 * corrs[2]));*/
			val = INFINITY;
		} else
			val =
				-llhd3DKumaraswamyGaussiancopulas(alphas, betas, corrs, xx->X, xx->n);
	}

	/*  printf("val = %f\n", val);*/

	return val;
}

void MoMKumaraswamy1D(double *X, unsigned int n, double init[]) {
	const double abstol = -INFINITY; /* not just not needed for functions that
					    can be negative, but should be explicitly set to be
					    ignored, therefore, set at -INFINITY
					  *** for nonnegative functions, this is not an option ***
					  */
	const double reltol = 1e-6;
	const double alpha = 1.0; /* default  reflection factor */
	const double beta = 0.5;  /* default contraction factor */
	const double gamma = 2.0; /* default expansion factor */
	const int trc = 0;        /* trace off */

	double final[2];
	double fmin;
	int fail, fncnt, maxit = 1e4;

	Real1DData *Y;

	Y = malloc(sizeof(Real1DData));

	MAKE_VECTOR(Y->X, n);

	Y->n = (int)n;
	for (unsigned int i = 0; i < n; i++) {
		Y->X[i] = X[i];
	}

	nelder_mead_min_2(2, init, final, &fmin, diffMOMKumaraswamy, &fail, abstol,
			  reltol, Y, alpha, beta, gamma, trc, &fncnt, maxit);

	init[0] = final[0];
	init[1] = final[1];

	printf("minimum negative loglikelihood = %f after %d iterations\n", fmin,
	       fncnt);

	FREE_VECTOR(Y->X);
	free(Y);

	return;
}

void MLEKumaraswamy1D(double *X, unsigned int n, double init[]) {
	const double abstol =
		-INFINITY; /* not just not needed for functions that can be negative,
			      but should be explicitly set to be ignored, therefore, set
			      at -INFINITY
			    *** for nonnegative functions, this is not an option ***
			    */
	const double reltol = 1e-6;
	const double alpha = 0.5; /* default  reflection factor */
	const double beta = 0.25; /* default contraction factor */
	const double gamma = 1.0; /* default expansion factor */
	const int trc = 0;        /* trace off */

	double final[2];
	double fmin;
	int fail, fncnt, maxit = 1e4;

	Real1DData *Y;

	Y = malloc(sizeof(Real1DData));

	MAKE_VECTOR(Y->X, n);

	Y->n = (int)n;
	for (unsigned int i = 0; i < n; i++) {
		Y->X[i] = X[i];
	}

	nelder_mead_min_2(2, init, final, &fmin, negllhdKumaraswamy, &fail, abstol,
			  reltol, Y, alpha, beta, gamma, trc, &fncnt, maxit);

	init[0] = final[0];
	init[1] = final[1];

	printf("minimum negative loglikelihood = %f after %d iterations\n", fmin,
	       fncnt);

	FREE_VECTOR(Y->X);
	free(Y);

	return;
}

void initMLEKswamyGaussCopula3D(double **X, unsigned int n, double init[],
				unsigned int method) {

	double pars[3][2];
	unsigned int k = 0;
	double **Z;

	MAKE_MATRIX(Z, 3, n);

	for (unsigned int i = 0; i < 3; i++) {
		pars[i][0] = 2;
		pars[i][1] = 2;
	}

	printf("Starting initialization:\n");

	for (unsigned int i = 0; i < 3; i++) {
		if (method)
			MLEKumaraswamy1D(X[i], n, pars[i]);
		else
			MoMKumaraswamy1D(X[i], n, pars[i]);

		for (unsigned int j = 0; j < 2; j++) {
			/*      printf("%f ", pars[i][j]);*/
			init[k++] = pars[i][j];
		}
	}

	for (unsigned int i = 0; i < 3; i++) {
		for (unsigned int j = 0; j < n; j++)
			Z[i][j] = r8_normal_01_cdf_inverse(
							   pKumaraswamy(X[i][j], pars[i][0], pars[i][1]));
	}

	/*  printf("\n");*/

	/*
	   for (unsigned int i = 0; i < 3; i++) {
	   for (unsigned int j = 0; j < 4; j++) {
	   printf("%f %f \n", X[i][j],
	   pKumaraswamy(X[i][j], pars[i][0], pars[i][1]));
	   }
	   } */
	for (unsigned int i = 0; i < 3; i++)
		for (unsigned int j = (i + 1); j < 3; j++)
			init[k++] = MIN(MAX(correlation(Z[i], Z[j], n), -0.90), 0.90);
			//init[k++] = MIN(MAX(correlation(Z[i], Z[j], n), -0.95), 0.95);

	printf("Initial values are:\n");

	for (unsigned int i = 0; i < 9; i++)
		printf("%f ", init[i]);

	printf("\nDone with initialization\n");

	FREE_MATRIX(Z);
	return;
}

void MLEKswamyGaussCopula3D(double **X, unsigned int n, double init[]) {
	const double abstol =
		-INFINITY; /* not just not needed for functions that can be negative,
			      but should be explicitly set to be ignored, therefore, set
			      at -INFINITY
			    *** for nonnegative functions, this is not an option ***
			    */
	const double reltol = 1e-20;
	const double alpha = 0.5; /* default  reflection factor */
	const double beta = 0.25; /* default contraction factor */
	const double gamma = 1.0; /* default expansion factor */
	const int trc = 0;        /* trace off */

	double final[9];
	double fmin;
	int fail, fncnt, maxit = 1e4;

	Real3DData *Y;

	Y = malloc(sizeof(Real3DData));

	MAKE_MATRIX(Y->X, 3, n);

	Y->n = (int)n;

	for (unsigned int j = 0; j < 3; j++)
		for (unsigned int i = 0; i < n; i++)
			Y->X[j][i] = X[j][i];

	initMLEKswamyGaussCopula3D(X, n, init, 0);

	for (unsigned int i = 0; i < 9; i++)
		printf("%f ", init[i]);
	printf("\n");

	printf("Starting grand Nelder Mead\n");

	nelder_mead_min_2(9, init, final, &fmin, negllhdKswamyGaussCopula3D, &fail,
			  abstol, reltol, Y, alpha, beta, gamma, trc, &fncnt, maxit);

	if (!fail) {
		for (unsigned int i = 0; i < 9; i++)
			init[i] = final[i];
	}
	printf("fail = %d: minimum negative loglikelihood = %f after %d iterations\n",
	       fail, fmin, fncnt);

	FREE_MATRIX(Y->X);
	free(Y);

	return;
}

// New function, which is a slight modification of MLEKswamyGaussCopula3D() function, added on Sep 14, 2025.
void MLEKswamyGaussCopula3D_v1(double **X, unsigned int n, double init[], double res[]) {
	const double abstol =
		-INFINITY; /* not just not needed for functions that can be negative,
			      but should be explicitly set to be ignored, therefore, set
			      at -INFINITY
			    *** for nonnegative functions, this is not an option ***
			    */
	const double reltol = 1e-20;
	const double alpha = 0.5; /* default  reflection factor */
	const double beta = 0.25; /* default contraction factor */
	const double gamma = 1.0; /* default expansion factor */
	const int trc = 0;        /* trace off */

	double final[9];
	double fmin;
	int fail, fncnt, maxit = 1e4;

	Real3DData *Y;

	Y = malloc(sizeof(Real3DData));

	MAKE_MATRIX(Y->X, 3, n);

	Y->n = (int)n;

	for (unsigned int j = 0; j < 3; j++)
		for (unsigned int i = 0; i < n; i++)
			Y->X[j][i] = X[j][i];

	initMLEKswamyGaussCopula3D(X, n, init, 0);

	for (unsigned int i = 0; i < 9; i++){
		res[i] = init[i];
		//printf("%f ", init[i]);
	}
	//printf("\n");

	printf("Starting grand Nelder Mead\n");

	nelder_mead_min_2(9, init, final, &fmin, negllhdKswamyGaussCopula3D, &fail,
			  abstol, reltol, Y, alpha, beta, gamma, trc, &fncnt, maxit);
	
	//for (unsigned int i = 0; i < 9; i++){
	//	printf("%f ", init[i]);
	//}
	//printf("\n");
	
	if (!fail) {
		for (unsigned int i = 0; i < 9; i++)
			init[i] = final[i];
	}
	printf("Final MLE estimates.\n");
	for (unsigned int i = 0; i < 9; i++){
		printf("%f ", init[i]);
	}
	printf("\n");
	printf("fail = %d: minimum negative loglikelihood = %f after %d iterations\n",
	       fail, fmin, fncnt);

	FREE_MATRIX(Y->X);
	free(Y);

	return;
}


