/* Header File defined for functions mentioned in source file <EM_new_v2.c> file
 * */

#ifndef EM_NEW_V2_H
#define EM_NEW_V2_H

//#include "as241.h"

#include "as241_sep25.h"

//#define TRUNCATE(X) ( (X) < 2.5e-324) ? ( r8_normal_01_cdf_inverse(2.5e-324) ) : (( X > (1-(2.5e-324))) ? (-r8_normal_01_cdf_inverse(2.5e-324)) : (r8_normal_01_cdf_inverse(X)));


void kumaraPDF_new_trans(double **arr, int r, int c, double *par,double *res);

double comp_density_EM(double *data, int len, double *alpha, double *beta,
						double *rho, int data_col, int comp_num);

double obs_lhood(double **arr, int r, int c, double **par, int rpar, double *pi);

/*double llhd3DKumaraswamyGaussiancopulas_EM(double alphas[], double betas[],
					   double rhos[], double **X,
					   unsigned int n, double **pmat, double *pi, int g);*/

static inline double llhd3DKumaraswamyGaussiancopulas_EM(double alphas[], double betas[],
					   double rhos[], double **X,
					   unsigned int n, double **pmat, double *pi, int g);

//double neg_lhood_EM(int npar, double *par, void *ex);

static inline double neg_lhood_EM(int npar, double *par, void *ex);

void pmat_func(double **data, int r, int c, double **par, int rpar, double *pi, double **pmat);

void M_step_1_EM_new(double **prob_mat, double *pi, int r, int g);

void M_step_2_EM_new(double **data, int rdata, int cdata, double **par, int rpar, int cpar, double **prob_matrix, double *pi, int iter, int *nm_flag);

void EM(double **data, int rdata, int cdata, double **par, int row_par,int col_par,double *pi,int prob_size,double **prob_matrix, char *str);

double max_ind_EM(double *arr, int *size);

void identify_cluster_EM(int *ind, double **pmat, int *p_row, int *p_col);

void save_file_int_1D_data_EM(const char *str, int *arr, int *size);

void createVector_file(char *str, double *arr,int size);

int chk_Prob_file(char *str, int row_prob, int col_prob, int ncomp, int row_par_init);

void EM_inital_val(double **data, int rdata, int cdata, int row_par, int col_par, double **par, double **prob_matrix, double *pi, int *pi_flag, double *obs_llhood, int *NM_fail_flag, int *em_status_flag,int *obs_llhood_flag);

void generateRandomValues(double grid[], int grid_len, double *random_marginal, int rand_marg_len);

void getInitialValues(double **data, int rdata, int cdata, double **par, int rpar, int cpar, double *pi, double grid[], int grid_len);

void index_max_vector(int *ind, double *pmat, int p_length);

int pars_convergence(double **par_old, double **par_new, double tol, int rpar, int c, double *pi_old, double *pi_new);

double max_vec(double *vec, int *size);

static inline double log_marg_moment(double alpha, double beta, int n);

static inline double log_marg_median(double alpha, double beta);

static inline double marg_sd(double alpha, double beta);

#endif
