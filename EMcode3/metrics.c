/* Author: Samipan Majumder
Email: samipan@iastate.edu
Date Created: 2025-04-29
Date Last Modified: 2025-09-18
Project: Model-based Color-quantization with Gaussian Copula Model with Kumaraswamy Marginal distribution.
Encoding: text/x-c; charset=us-ascii 

DESCRIPTION: C code to compute the Metrics - Mean, Median and Mode - of Gaussian Copula
 * Model with Kumaraswamy distribution, where, the form of the metrics is
 * basically the form of metrics applicable for Kumaraswamy distribution.
 *
 * Please refer to https://en.wikipedia.org/wiki/Kumaraswamy_distribution for
 * knowing about the mathematical expression for computing mean, median and mode
 * of Kumaraswamy Distribution.
 *
 * This code takes as input <Parameter Estimates File> as the command-line
 * argument.
 *
 * So, this code can be executed after computing the parameter estimates from
 * the Joint MLE based on K-means Clustering as well as after the final
 * parameter estimates from the EM algorithm.
 *
 * NOTE: The output of the metrics is expected to be between 0 and 1, since the
 * parameter estimates are strictly positive. But, sometimes, if the parameter estimates are very close to ZERO, then, after transforming them to [0,1] scale, the result may appear as negative. It has been observed in the case of Mode and once in the case of Median. For Mode, both the parameters have to be at least 1.0, otherwise, the output will be shown as ZERO. As for Mean, in case of very high parameter estimates, a fix involving lgamma function has been included, so that, values are finite.
 *
  Here, memory allocation and deallocation is done by functions declared in <array_sep25.h> header file.
  
 * */



/*

   To compile follow the steps:

   1) gcc -c data_IO.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

   2)  gcc -o metrics metrics.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3 

// The followig is optional , in case of Segmentation fault error
gcc -o metrics metrics.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -fsanitize=address

To execute: ./metrics -f <EM_Estimated_Parameters_File_Name Path>

*/


#include "header_files.h"
#include "constants.h"
#include "data_IO.h" /* For use with data I/O and data manipulation functions.*/
#include "array_sep25.h" /* Shared by Prof. Maitra in Sep 2025, providing function/MACRO definitions for dynamically
							allocating and deallocating data structures in code.*/

void compute_mean(double **arr, double **res, int *r, int *c);

void compute_median(double **arr, double **res, int *r, int *c);

void compute_mode(double **arr, double **res, int *r, int *c);






void compute_mean(double **arr, double **res, int *r, int *c)
	/* double **arr = Pointer-to-pointer of type double to a 2D-array of parameter estimates. Marginal Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3).
	   double **res = Pointer-to-pointer of type double to a 2D-array of the Results of Mean metric based on parameter estimates.
	   int *r = Pointer of type int storing the row-dimension of 2d-array of **arr and **res.
	   int *c = Pointer of type int storing the column-dimension of 2d-array of **arr and **res.*/
{
	double alpha, beta;
	int k;
	for (int i = 0;i<(*r);i++){
		k = 0;		
		for (int j = 0 ;j<(*c);j++){
			
			alpha = arr[i][k++]; 
			beta = arr[i][k++];

			//printf("arr[%d][%d] = %f, arr[%d][%d] = %f,tgamma(1.0 + (1.0/arr[i][j])) = %f,tgamma(arr[i][3+j]) = %f,tgamma(1.0 + (1.0/arr[i][j])+arr[i][3+j]) = %f\n",i,j, arr[i][j],i,3+j,arr[i][3+j],tgamma(1.0 + (1.0/arr[i][j])),tgamma(arr[i][3+j]),tgamma(1.0 + (1.0/arr[i][j])+arr[i][3+j]));

			//res[i][j] = (arr[i][3+j]*tgamma(1.0 + (1.0/arr[i][j]))*tgamma(arr[i][3+j]))/(tgamma(1.0 + (1.0/arr[i][j])+arr[i][3+j]));
			
			res[i][j] = (beta*tgamma(1.0 + (1.0/alpha))*tgamma(beta))/(tgamma(1.0 + (1.0/alpha)+beta));

			if (!isfinite(res[i][j])){
				//res[i][j] = (log(arr[i][3+j])+lgamma(1 + (1/arr[i][j])) + lgamma(arr[i][3+j]))-(lgamma(1 + (1/arr[i][j]) + arr[i][3+j]));
				res[i][j] =  (log(beta)+lgamma(1 + (1/alpha)) + lgamma(beta))-(lgamma(1 + (1/alpha) + beta));
				res[i][j] = exp(res[i][j]);
			}

			//printf("res[%d][%d] = %f\n",i,j,res[i][j]);
			//res[i][j] = gsl_cdf_gaussian_P(res[i][j], 1.0);

			res[i][j] = (res[i][j]*257.0-1.0)/255.0;
			res[i][j] = (res[i][j]<0)?(0):(res[i][j]);

			//printf("After back-transformation res[%d][%d] = %f\n",i,j,res[i][j]);
			//res[i][j] = (isnan(res[i][j]))?(0):(res[i][j]);
		}
	}
	return;
} 

void compute_median(double **arr, double **res, int *r, int *c)
	/* double **arr = Pointer-to-pointer of type double to a 2D-array of parameter estimates. Marginal Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3).
	   double **res = Pointer-to-pointer of type double to a 2D-array of the Results of Median metric based on parameter estimates.
	   int *r = Pointer of type int storing the row-dimension of 2d-array of **arr and **res.
	   int *c = Pointer of type int storing the column-dimension of 2d-array of **arr and **res.*/

{
	double alpha,beta;
	int k;
	for (int i = 0;i<(*r);i++){
		k=0;
		for (int j = 0;j<(*c);j++){
			alpha = arr[i][k++]; 
			beta = arr[i][k++];
			//res[i][j] = pow(1 - pow(2.0,(-1.0)*(1.0/arr[i][3+j])),1.0/arr[i][j]);
			res[i][j] = pow(1 - pow(2.0,-1.0/beta),1.0/alpha);
			//res[i][j] = gsl_cdf_gaussian_P(res[i][j], 1.0);
			res[i][j] = (res[i][j]*257.0-1.0)/255.0;
			res[i][j] = (res[i][j]<0)?(0):(res[i][j]);
		}
	}

	return;
}

void compute_mode(double **arr, double **res, int *r, int *c)
	/* double **arr = Pointer-to-pointer of type double to a 2D-array of parameter estimates. Marginal Parameters arranged: (alpha_1,beta_1,alpha_2,beta_2,alpha_3,beta_3).
	   double **res = Pointer-to-pointer of type double to a 2D-array of the Results of Mode metric based on parameter estimates.
	   int *r = Pointer of type int storing the row-dimension of 2d-array of **arr and **res.
	   int *c = Pointer of type int storing the column-dimension of 2d-array of **arr and **res.*/
{
	double alpha,beta;
	int k;
	for (int i = 0;i<(*r);i++){
		k=0;
		for (int j = 0;j<(*c);j++){
			alpha = arr[i][k++]; 
			beta = arr[i][k++];
			//if ((arr[i][j]>1.0 && arr[i][3+j]>1.0) || (arr[i][j]==1.0 && arr[i][3+j]>1.0) || (arr[i][j]>1.0 && arr[i][3+j]==1.0)){
			if ((alpha>1.0 && beta>1.0) || (alpha==1.0 && beta>1.0) || (alpha>1.0 && beta==1.0)){	
				//res[i][j] = pow((arr[i][j]-1.0)/(arr[i][j]*arr[i][3+j]-1.0),1.0/arr[i][j]);
				res[i][j] = pow((alpha-1.0)/(alpha*beta-1.0),1.0/alpha);
				//res[i][j] = gsl_cdf_gaussian_P(res[i][j], 1.0);
				res[i][j] = (res[i][j]*257.0-1.0)/255.0;
				res[i][j] = (res[i][j]<0)?(0):(res[i][j]);
			}
		}
	}
	return;
}

int main(int argc, char*argv[]){
	clock_t begin = clock();
	if (argc != 3) {
		fprintf(stderr, "Usage: %s -f <Estimated_Parameters_File_Name Path>\n", argv[0]);
		return EXIT_FAILURE;
	}

	char *file_path = NULL;
	for (int i = 0;i<argc;i++){
		if (strcmp(argv[i], "-f") == 0) {
			if ((i+1)<argc){file_path = argv[i + 1];}
			break;
		}
	}

	if (file_path){

		int r = 0, c = 0, n_marg = N_MARGINAL, n_p = P; /* N_MARGINAL = 6 and P = 3 defined in <constants.h>.*/
		checkDim_file(file_path, &r, &c);
		printf("Dimensions of Input File: Rows = %d, Columns = %d\n",r,c);
		//if (r != G || c != NPAM){
		if (c != NPAM){ /* NPAM=9 defined in <constants.h>. */
			fprintf(stderr, "Wrong Estimated_Parameters_File arguments provided.\n");
			return EXIT_FAILURE;
		} else {
			double **arr;
			//arr = create_2D_array(&r, &n_marg);
			MAKE_MATRIX(arr,r,n_marg); /* MAKE_MATRIX defined in <array_sep25.h>. */
			init_2D_array(arr,&r,&n_marg); /* init_2D_array() defined in <data_IO.h>. */
			//printMatrix(arr,&r,r,&n_marg,0);
			//fill_2D_array(arr,&r,&n_marg,5);
			//printMatrix(arr,&r,r,&n_marg,0);
			//printMatrix(arr,&r,r,&n_marg,0);
			createMatrix_file(file_path, arr, &r, &n_marg); /* createMatrix_file() defined in <data_IO.h>. */
			printMatrix(arr,&r,r,&n_marg,0); /* printMatrix() defined in <data_IO.h>. */

			// Create Arrays for Computing Mean, Median, Mode
			double **means, **median, **mode;
			//means = create_2D_array(&r, &n_p);
			MAKE_MATRIX(means,r,n_p);
			init_2D_array(means,&r,&n_p);
			//median = create_2D_array(&r, &n_p);
			MAKE_MATRIX(median,r,n_p);
			init_2D_array(median,&r,&n_p);
			//mode = create_2D_array(&r, &n_p);
			MAKE_MATRIX(mode,r,n_p);
			init_2D_array(mode,&r,&n_p);

			compute_mean(arr, means, &r, &n_p); // Compute Mean
			compute_median(arr, median, &r, &n_p); // Compute Median
			compute_mode(arr, mode, &r, &n_p); // Compute Mode

			printf("Mean Computation After Transformation to Original Scale\n");
			printMatrix(means,&r,r,&n_p,0);
			printf("Median Metric After Transformation to Original Scale\n");
			printMatrix(median,&r,r,&n_p,0);
			printf("Mode Metric After Transformation to Original Scale\n");
			printMatrix(mode,&r,r,&n_p,0);

			char str1[100], str2[100], str3[100];
			/*
			   char *substr1[] = {"kmeans","kmean","KMEANS", "KMEAN","Kmeans","Kmean","EM","em","Em","eM"};
			   for (int i = 0;i<(int)(sizeof(substr1)/sizeof(substr1[0]));i++){
			   if (strstr(file_path,substr1[i])){
			   strcat(str1,substr1[i]);
			   strcat(str2,substr1[i]);
			   strcat(str3,substr1[i]);
			   break;
			   }
			   }

			   strcat(str1,"_Means_Metric.out");
			   */

			//            data_sim_RGB_R_v3_Kmeans_Pars_Values.out;
			
			if (strstr(file_path,"_Pars")){
			update_filename(file_path,"_Pars","Means_Metric.out",str1); //_Pars_Values
			update_filename(file_path,"_Pars","Median_Metric.out",str2); ////_Pars_Values
			update_filename(file_path,"_Pars","Mode_Metric.out",str3); //_Pars_Values
			} else {
			update_filename(file_path,".out","Means_Metric.out",str1); /* update_filename() defined in <data_IO.h>. */
			update_filename(file_path,".out","Median_Metric.out",str2); 
			update_filename(file_path,".out","Mode_Metric.out",str3); 
			}

			//save_file_2D_data("EM_Means_Metric.out", (void **)means, &r, &n_p, 'd');
			//save_file_2D_data(str1, (void **)means, &r, &n_p, 'd');
			save_file_dbl_2D_data(str1, means, &r, &n_p); /* save_file_dbl_2D_data() defined in <data_IO.h>. */
			printf("Means Metric saved to file <%s>\n",str1);
			//save_file_2D_data("EM_Median_Metric.out", (void **)median, &r, &n_p, 'd');
			//strcat(str2,"_Median_Metric.out");
			//save_file_2D_data(str2, (void **)median, &r, &n_p, 'd');
			save_file_dbl_2D_data(str2, median, &r, &n_p);
			printf("Median Metric saved to file <%s>\n",str2);
			//strcat(str3,"_Mode_Metric.out");
			//save_file_2D_data("EM_Mode_Metric.out", (void **)mode, &r, &n_p, 'd');
			//save_file_2D_data(str3, (void **)mode, &r, &n_p, 'd');
			save_file_dbl_2D_data(str3, mode, &r, &n_p);
			printf("Mode Metric saved to file <%s>\n",str3);

			// Free Memory
			//free_2D_array(mode,&r);
			FREE_MATRIX(mode); /* FREE_MATRIX defined in <array_sep25.h>. */
			//free_2D_array(median,&r);
			FREE_MATRIX(median);
			//free_2D_array(means,&r);
			FREE_MATRIX(means);
			//free_2D_array(arr,&r);
			FREE_MATRIX(arr);
			file_path=NULL;
			//str1=NULL;
			//str2=NULL;
			//str3=NULL;
		}
	}
		else {
			fprintf(stderr, "Invalid arguments provided.\n");
			return EXIT_FAILURE;

		}
		clock_t end = clock();
		printf("\n \"Metrics (Mean/Median/Mode) Computation based on parameter estimates either from K-means Joint MLE or from EM algorithm\" Program's total Execution Time in seconds = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);
		return EXIT_SUCCESS;
	}
