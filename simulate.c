/*
 * Code to simulate a dataset given the command-line arugments of sample size and number of variables, to randomly generate data from Gaussian Copula with Kumaraswamy Marginal Distribution.
 *
 * // To compile to a (.o) object file.
 * gcc -c simulate.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 *
 * // To create debugging symbols for gnu or valgrind
 * gcc -c simulate.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g
 * OR
 * gcc -o simulate simulate.c data_IO.o marginal.o MLE_new.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g
 * 
 * // To use -fsanitize=address flag
 * gcc -o simulate simulate.c data_IO.o marginal.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -fsanitize=address -fno-omit-frame-pointer
 *
 * // To create executable file.
 * gcc -o simulate simulate.c data_IO.o marginal.o compute.o nelder_mead_min.o MLE_new.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 * //gcc -o simulate simulate.c data_IO.o marginal.o MLE_new.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 *
 * // To use valgrind
 * valgrind --tool=memcheck --leak-check=yes --show-reachable=yes --num-callers=20  --track-fds=yes --track-origins=yes -v ./simulate -n <Integer> -p <Integer>
 * 
 *
 *
 * */





#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
//#include "marginal.h"
//#include "MLE_new_v1.h"
#include "array_sep25.h"
#include "findKswamyGaussCopula3DNMM1_v1.h"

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
				// printf(" gsl_matrix_get(mat,i,j) = %f , gsl_vector_get(vec,j) = %f, gsl_vector_get(temp,j) = %f\n",gsl_matrix_get(mat,i,j),                             gsl_vector_get(vec,j), gsl_vector_get(temp,j));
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

	double **res; // = create_2D_array(&n,&col);
	MAKE_MATRIX(res,n,col);

	gsl_vector *mu = gsl_vector_alloc((size_t)col);
	gsl_vector_set_zero(mu);
	gsl_vector *r_mvrnorm_vec = gsl_vector_alloc((size_t)col);
	gsl_matrix *rmat = gsl_matrix_alloc((size_t)col, (size_t)col);
	Copy_Matrix_Data(R_mat, NULL, NULL, rmat, &col, &col);

	//printf("Original Correlation Matrix\n");
	//printMatrix(R_mat,&col,col,&col,0);
	//printf("\n");
	//printMatrix_gsl(rmat,&col,col,&col,0);

	gsl_linalg_cholesky_decomp1(rmat);
	
	//printf("After Cholesky Decomposition\n");
	//printMatrix_gsl(rmat,&col,col,&col,0);
	/* These functions factorize the symmetric, positive-definite square matrix A into the Cholesky decomposition A = L L^T (or A = L L^{\dagger} for the complex case). On input, the values from the diagonal and lower-triangular part of the matrix A are used (the upper triangular part is ignored). On output the diagonal and lower triangular part of the input matrix A contain the matrix L, while the upper triangular part contains the original matrix. If the matrix is not positive-definite then the decomposition will fail, returning the error code GSL_EDOM. */
	// Refer to https://www.gnu.org/software/gsl/doc/html/linalg.html#cholesky-decomposition

	//printf("Correlation Matrix after Cholesky Decomposition.\n");
	//printMatrix_gsl(rmat,&col,col,&col,0);
	gsl_matrix_set(rmat, 0, 1, 0);
	gsl_matrix_set(rmat, 0, 2, 0);
	gsl_matrix_set(rmat, 1, 2, 0);
	//printf("Correlation Matrix after Cholesky Decomposition, only Lower Triangular Matrix.\n");
	//printMatrix_gsl(rmat,&col,col,&col,0);

	//int num = 1;
	int flag;

	for (int i = 0;i<n;i++){

		do {
			flag = 0;
			gsl_ran_multivariate_gaussian(r, mu, rmat, r_mvrnorm_vec);

			matvec_product_gsl(rmat, &col, &col, r_mvrnorm_vec, &col, r_mvrnorm_vec, &col,1);

			gsl_vector_add(r_mvrnorm_vec,mu);

			for (int j = 0;j<col;j++){
				res[i][j] = gsl_vector_get(r_mvrnorm_vec,(size_t)j);
				res[i][j] = gsl_cdf_gaussian_P(res[i][j], 1);
				//qMarginal(&res[i][j], &data[i][j], &num, a_vec[j], b_vec[j]);
				data[i][j] = qKumaraswamy(res[i][j], a_vec[j], b_vec[j]);
				if (data[i][j]<0 || data[i][j]>1) {flag = 1;}
			}		
		} while (flag);

	}

	// Free Memory

	gsl_matrix_free(rmat);
	gsl_vector_free(r_mvrnorm_vec);
	gsl_vector_free(mu);
	//free_2D_array(res,&n);
	FREE_MATRIX(res);
	gsl_rng_free(r);

	return;
}



//double **simulateData(double **data, int n, int col, double *alpha, double *beta, double *rho)
void simulateData(double **data, int n, int col, double *alpha, double *beta, double *rho){
	double **rmat; // = create_2D_array(&col,&col);
	MAKE_MATRIX(rmat,col,col);
	gen_Diag_Mat(rmat,&col,&col,1);
	rmat[0][1] = rmat[1][0] = rho[0];
	rmat[0][2] = rmat[2][0] = rho[1];
	rmat[1][2] = rmat[2][1] = rho[2];
	rMarginalGaussianCopula(data, n, col, alpha, beta, rmat);

	/*for (int i = 0;i<n;i++){
	  for (int j = 0;j<col;j++){
	  data[i][j] = (data[i][j] +1.0)/257.0;
	  }
	  }*/

	//free_2D_array(rmat,&col);
	FREE_MATRIX(rmat);
	return;
}

int main(int argc, char *argv[]){
	clock_t begin = clock();
	if (argc != 7) {
		fprintf(stderr, "Usage: %s -n <Sample Size Integer> -p <Number of Column Integer> -k <no. of components>\n", argv[0]);
		return EXIT_FAILURE;
	}

	int n,col,k,b1=0,b2=0,b3=0;
	for (int i = 0; i < (argc); i++) {
		if (strcmp(argv[i], "-n") == 0) {
			if ((i+1)<argc){b1=sscanf(argv[i + 1],"%d",&n);}
		} else if (strcmp(argv[i], "-p") == 0) {
			if ((i+1)<argc){b2=sscanf(argv[i + 1],"%d",&col);}
		} else if (strcmp(argv[i], "-k") == 0) {
			if ((i+1)<argc){b3=sscanf(argv[i + 1],"%d",&k);}
		}
	}
	if (b1!=1 || b2!=1 || b3!=1){
		fprintf(stderr,"Integer arguments required\n");
		return EXIT_FAILURE;
	} else if (n<=0 || col<=0 || k<=0){
		fprintf(stderr,"All Integer arguments Must be Positive\n");
		return EXIT_FAILURE;
	}
	printf("n = %d; p = %d, k = %d\n",n,col,k);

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

	double *pi, tmp, sum=0; // double *pi = create_1D_array(&k)
	MAKE_VECTOR(pi,k);
	int flag;
	for (int i = 0;i<(k-1);i++){
		flag = 0;
		while (!flag){
			tmp = gsl_rng_uniform_pos(r);	/* defined in <gsl_rng.h>; Uniform between 0 and 1. */		
			if ((sum+tmp)<1){
				pi[i] = tmp;
				flag = 1;
			}
		}
		sum += pi[i];
	}
	pi[k-1] = 1 - sum;

	int npar = 9;
	double **par; //= create_2D_array(&k,&npar);
	MAKE_MATRIX(par,k,npar);
	double alpha[col], beta[col], rho[col];

	//double *alpha = create_1D_array(&col);
	//double *beta = create_1D_array(&col);
	//double *rho = create_1D_array(&col);

	int tmpSize1 = (col+1)*col;
	double *tmp_rnorm_vec; // = create_1D_array(&tmpSize);
	MAKE_VECTOR(tmp_rnorm_vec,tmpSize1);

	int tmpSize = col+1;		
	double **temp; // = create_2D_array(&tmpSize,&col);
	MAKE_MATRIX(temp,tmpSize,col);

	double *tmp1, *tmp2; // = create_1D_array(&tmpSize), = create_1D_array(&tmpSize);
	MAKE_VECTOR(tmp1,tmpSize);
	MAKE_VECTOR(tmp2,tmpSize);

	int count;

	for (int j = 0;j<k;j++){

		for (int i = 0;i<col;i++){
			flag = 0;
			do {
				alpha[i] = 1 +  gsl_rng_uniform_pos(r);
				beta[i] = 1 +  gsl_rng_uniform_pos(r);
				if (MIN(alpha[i],beta[i])<=1) flag=1; else flag=0;
				
				// if ((fabs(log_marg_moment(alphas[l],betas[l],1)-log_marg_median(alphas[l],betas[l]))>1e-4) || marg_sd(alphas[l],betas[l])>5e-2 || (fabs(corrs[l]) > 0.99)) flag=1; else flag=0;
				// if ((fabs(log_marg_moment(alphas[l],betas[l],1)-log_marg_median(alphas[l],betas[l]))>1e-4) || (fabs(corrs[l]) > 0.99)) flag=1; else flag=0;
			
			} while (flag);
		}

		do {
			flag=0;
			init_1D_array(tmp_rnorm_vec,&tmpSize1);
			init_1D_array(tmp1,&tmpSize);
			init_1D_array(tmp2,&tmpSize);
			init_2D_array(temp,&tmpSize,&col);

			for (int i = 0;i<tmpSize1;i++){
				tmp_rnorm_vec[i] = gsl_ran_ugaussian(r);
			}
			printf("Random N(0,1) vector values\n");
			printVector(tmp_rnorm_vec,&tmpSize1);


			for (int i = 0;i<col;i++){
				for (int l = 0;l<tmpSize;l++){
					temp[l][i] = tmp_rnorm_vec[l+col*i];
				}
			}


			for (int i = 0;i<(col-1);i++){
				for (int l = i+1;l<col;l++){
					for (int m = 0;m<tmpSize;m++){
						tmp1[m] = temp[m][i];
						tmp2[m] = temp[m][l];
					}
					rho[(l==(col-1)&&(i==(col-2)))?(l):(l-1)] = gsl_stats_correlation(tmp1, 1, tmp2, 1, (size_t)tmpSize);
				}
			}

			if (detcorr3mat(rho[0], rho[1], rho[2]) < 1e-5)
				flag = 1;
			else if (fabs(rho[0])>0.90 || fabs(rho[1])>0.90 || fabs(rho[2])>0.90)
				flag = 1;
			else
				flag = 0;

		} while (flag);


		count = 0;
		for (int i = 0;i<col;i++){
			par[j][count++] = alpha[i];
			par[j][count++] = beta[i];				 
		}

		memcpy(&par[j][count],&rho[0],(size_t)col*sizeof(double));
	}


	//memcpy(alpha,&par[0],(size_t)3*sizeof(double));
	//memcpy(beta,&par[3],(size_t)3*sizeof(double));
	//memcpy(rho,&par[6],(size_t)3*sizeof(double));

	double **sim_data; // = create_2D_array(&n,&col);
	MAKE_MATRIX(sim_data,n,col);
	tmp=0;
	count = 0;
	double diff;
	int cluster[n], comp[k];
	init_1D_int_array(comp, &k);

	for (int index = 0;index<n;index++){
		tmp  = gsl_rng_uniform_pos(r);
		diff = 0;

		for (int i = 0;i<k;i++){
			if (tmp<=pi[i]){
			//	count = i;
			//	break;
				
				if (!diff){
					diff = fabs(tmp-pi[i]);
					count = i;
				} else if (fabs(tmp-pi[i])<diff){
					diff = fabs(tmp-pi[i]);
					count = i;
				}
			}
		}

		comp[count]++;

		tmpSize = 0;
		for (int i = 0;i<col;i++){
			alpha[i] = par[count][tmpSize++]; 
			beta[i] = par[count][tmpSize++];				 
		}		
		memcpy(&rho[0],&par[count][tmpSize],(size_t)col*sizeof(double));

		simulateData(&sim_data[index], 1, col, alpha, beta, rho);

		cluster[index]=count;
	}

	printf("True Component Probability Vector pi_g\n");
	printVector(pi,&k);
	printf("\n");
	printf("True Population Parameters for Data Simulation\n");
	printf("alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3,rho_12,rho_13,rho_23\n");
	printMatrix(par,&k,k,&npar,0);
	printf("\n");

	printf("Component Distribution\n");
	print_int_Vector(comp,&k);
	printf("\n");
	flag = 0;
	for (int i = 0;i<k;i++)
		flag+=comp[i];
	printf("Sum total of Component distribution = %d\n",flag);
	printf("\n");
	/*printf("Alpha Parameter\n");
	  printVector(alpha,&col);
	  printf("Beta Parameter\n");
	  printVector(beta,&col);
	  printf("Rho Parameter\n");
	  printVector(rho,&col);*/

	printf("Head of Simulated Data as follows\n");
	printMatrix(sim_data,&n,20,&col,0);
	printf("\n");
	printf("Tail of Simulated Data as follows\n");  
	printMatrix(sim_data,&n,20,&col,1);
	printf("\n");

	printf("Head of cluster assignments\n");
	for (int i = 0;i<20;i++){
		printf("%d\n",cluster[i]);				
	}
	printf("\n");
	printf("Tail of cluster assignments\n");
	for (int i = n-20+1;i<n;i++){
		printf("%d\n",cluster[i]);				
	}
	printf("\n");


	// Cited from google-search "https://tinyurl.com/timestamp-in-C"
	time_t now = time(NULL);
	struct tm *t = localtime(&now);
	char timestamp[30];
	strftime(timestamp, sizeof(timestamp), "%Y-%b-%d_%H-%M-%S", t);
	strcat(timestamp,".out");
	//printf("timestamp = %s\n",timestamp);

	char filename[100], name[50], num_str[20];  

	// *str="data_RGB_simulate" ;
	//printf("file = %s\n",filename);
	//FILE *fp = fopen(filename,"w");
	//if (fp==NULL){
	//   fprintf(stderr, "Error opening the file: <%s>\n",filename);
	//  return EXIT_FAILURE;
	//}
	//fprintf(fp,"True Parameter alpha = ");

	//save_file_string_data_mode(filename, "True Parameter alpha = ", 0, 0);
	//save_file_1D_data_mode(filename, (void *)alpha, &col, 'd',1);
	//save_file_dbl_1D_data_mode(filename, alpha, &col,1);
	//fprintf(fp,"\nTrue Parameter beta = ");
	//save_file_string_data_mode(filename, "True Parameter beta = ", 0, 1);
	//save_file_1D_data_mode(filename, (void *)beta, &col, 'd',1);
	//fprintf(fp,"\nTrue Parameter rho = ");
	//save_file_string_data_mode(filename, "True Parameter rho = ", 0, 1);
	//save_file_1D_data_mode(filename, (void *)rho, &col, 'd',1);
	//fprintf(fp,"\nSimulated Data as follows.\n");
	//fprintf(fp, "%s %s %s\n","red","green","blue");
	//fclose(fp);
	//    save_file_dbl_2D_data("data_RGB_simulate.out", sim_data, &n, &col);
	//save_file_string_data_mode(filename, "Simulated Data as follows.", 1, 1);

	strcpy(filename,"");
	strcpy(name,"");
	strcpy(num_str,"");
	snprintf(num_str,sizeof(num_str),"%d",k);
	strcpy(name,"true_pars_sim_K_");
	strcat(name,num_str);
	//update_filename("true_pars_sim",NULL,timestamp,filename);
	update_filename(name,NULL,timestamp,filename);
	save_file_dbl_2D_data(filename, par, &k, &npar);	
	printf("True population parameters of Simulated Data saved to file <%s>\n",filename);

	strcpy(filename,"");
	strcpy(name,"");
	strcpy(name,"true_pi_sim_K_");
	strcat(name,num_str);
	//update_filename("true_pi_sim",NULL,timestamp,filename);
	update_filename(name,NULL,timestamp,filename);
	save_file_1D_data(filename, (void *) pi, &k, 'd');	
	printf("True population probability component of Simulated Data saved to file <%s>\n",filename);

	strcpy(filename,"");
	strcpy(name,"");
	strcpy(name,"data_sim_K_");
	strcat(name,num_str);
	//update_filename("data_sim",NULL,timestamp,filename);
	update_filename(name,NULL,timestamp,filename);
	save_file_string_data_mode(filename, "red green blue", 1, 1);
	save_file_dbl_2D_data_mode(filename, sim_data, &n, &col,1);
	printf("Simulated Data save to file <%s>\n",filename);
	
	strcpy(filename,"");
	strcpy(name,"");
	strcpy(name,"true_cluster_index_K_");
	strcat(name,num_str);
	//update_filename("true_cluster_index",NULL,timestamp,filename);
	update_filename(name,NULL,timestamp,filename);
	FILE *fout = fopen(filename, "w");
	if (!fout){
		fprintf(stderr,"Error opening file = %s\n",filename);
		return EXIT_FAILURE;
	} else {
	for (int i = 0; i < n; i++) fprintf(fout, "%d\n", cluster[i]);
	}
	fclose(fout);
	printf("True Cluster Index assignments of Simulated Data saved to file <%s>\n",filename);


	//    printf("Simulated Data save to file <%s>\n","data_RGB_simulate.out");
	//printf("Maximum Likelihood Estimation on the simulated is as follows...\n");
	//int npam = col*3;
	//findMLE(sim_data, n, col, &npam, NULL);


	//Free Memory
	//free_2D_array(sim_data,&n);
	FREE_MATRIX(sim_data);
	//free_1D_array(tmp1);
	FREE_VECTOR(tmp1);
	//free_1D_array(tmp2);
	FREE_VECTOR(tmp2);
	//free_2D_array(temp,&tmpSize);
	FREE_MATRIX(temp);
	//free_1D_array(tmp_rnorm_vec);
	FREE_VECTOR(tmp_rnorm_vec);
	//free_1D_array(alpha);
	//free_1D_array(beta);
	//free_1D_array(rho);
	gsl_rng_free(r);
	t = NULL;
	//str=NULL;
	
	clock_t end = clock();
	printf("Simulation code total execution time (in seconds) = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);

	return EXIT_SUCCESS;
}
