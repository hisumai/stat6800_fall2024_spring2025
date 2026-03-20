/* C code to perform K-means Clustering Algorithm with "K" number of clusters or
 * components, where K>=1 */

/**
 * To compile, follow the steps sequentially.

 * gcc -c kmeans++.c -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -O3
 * gcc -c kmeans.c -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -O3
 * gcc -c util.c -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas  -O3
// gcc -o testkmeans++_v1 testkmeans++_v1.c kmeans.o kmeans++.o util.o -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -g -O3
 * gcc -o testkmeans++_v1 testkmeans++_v1.c data_IO.o kmeans.o kmeans++.o util.o -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -O3


 To execute: ./testkmeans++_v1 -d <Data File> -k < Integer >=1 for number of k-means Cluster>

 **/



#include <stdio.h>
#include <stdlib.h>
#include "util_sep25.h"
#include "kmeans_sep25.h"
#include "kmeans++_sep25.h"
#include <string.h>                                                                                        
#include "data_IO.h" /* For additional I/O and data manipulation and file-save functions. */
#define K 16 /* Currently this K is not used and value of K>0 allowed; Number of k-means clusters or components.*/
#define MAX_LINE_LENGTH 1024
#include <time.h>

void kmeans_plusplus_best(double **x, size_t n, size_t p, size_t k,
			  size_t greedy, double **centers, size_t numbest, size_t no_change);


int main(int argc, char *argv[]){
	clock_t begin = clock();

	if (argc != 5) {
		fprintf(stderr, "Usage: %s -d <Data File> -k < Integer >=1 for number of k-means Cluster>\n", argv[0]);
		return EXIT_FAILURE;
	}

	char *data_file = NULL, *k_str=NULL;
	size_t k;

	for (int i = 0; i < (argc); i++) {
		if (strcmp(argv[i], "-d") == 0) {
			if ((i+1)<argc){data_file = argv[i + 1];}
		} else if (strcmp(argv[i], "-k") == 0) {
			if ((i+1)<argc){k_str = argv[i + 1];}
		}

	}

	if (!data_file || !k_str){
		fprintf(stderr, "Either Missing or Wrong Data_File <%s> OR Missing value of k <%s>argument provided.\n",data_file,k_str);
		return EXIT_FAILURE;
	}
	else if (sscanf(k_str,"%zu",&k)!=1){
		fprintf(stderr, "Failed to convert string to size_t.\n");
		return EXIT_FAILURE;
	}
	else if ((int)k<=0){
		fprintf(stderr, "Wrong value of k entered. K should be strictly positive\n");
		return EXIT_FAILURE;
	}
	printf("input k = %zu\n",k);

	double **x, **means, *w, wss = 0;
	size_t n=0, p=0, i, j, *iclass, *nc;
	int ifault,row=0,col=0;
	unsigned int seed1, seed2;
	row = (int)n;col=(int)p;
	checkDim_file(data_file,&row,&col);
	n = (size_t)row; p = (size_t)col;
	printf("Dimensions = Row = %zu, Column = %zu\n",n,p);

	FILE *finp, *fout;

	finp = fopen("random_kmeans.seed", "r");//This file needs to exist before executing the code. 
	fscanf(finp, "%u %u", &seed1, &seed2);
	fclose(finp);

	set_seed(seed1, seed2);

	MAKE_MATRIX(x, n, p);

	finp = fopen(data_file, "r");
	char line[MAX_LINE_LENGTH];
	fgets(line, sizeof(line), finp);// Skipping the First line of column headers.
	for (i = 0; i < n; i++) {
		for (j = 0; j < p; j++) fscanf(finp, "%lf,", &x[i][j]);
	}
	fclose(finp);

	printf("Done reading the data\n");

	int n1 = (int) n, p1 = (int) p;    
	printf("Head of Input data\n");
	printMatrix(x,&n1,20,&p1,0);
	printf("Tail of Input data\n");
	printMatrix(x,&n1,20,&p1,1);

	MAKE_MATRIX(means, k, p);

	kmeans_plusplus_best(x, n, p, k, 0, means, 10000, 100);
	printf("Done with kmeans++\n");

	MAKE_VECTOR(iclass, n);
	MAKE_VECTOR(nc, k);
	MAKE_VECTOR(w, k);

	kmeans(x, n, p, means, k, iclass, nc, 1000, w, &ifault); 
	printf("Done with k-means\n");
	printf("ifault = %d\n", ifault);

	char file_out_1[MAX_LINE_LENGTH], file_out_2[MAX_LINE_LENGTH], *token=NULL;
	char clust[20]; // For appending cluster number (value of K) along with filename for saving K-means Cluster Indicators and Cluster Means.
	strcpy(file_out_1,"");
	strcpy(file_out_2,"");
	strcpy(clust,"");
	token = strtok(data_file,"./");
	if (token){
		strcpy(file_out_1,token);
		strcpy(file_out_2,token);
	}
	if (contains_K_number(data_file) || contains_K_number(token)){
		strcat(file_out_1, "_cluster.out");
		strcat(file_out_2, "_cluster_means.out");
	} else {
		strcat(file_out_1,"_K_");
		strcat(file_out_2,"_K_");
		snprintf(clust,sizeof(clust),"%zu",k);
		strcat(file_out_1,clust);
		strcat(file_out_2,clust);
		strcat(file_out_1, "_cluster.out");
		strcat(file_out_2, "_cluster_means.out");
	}
	printf("%s %s\n",file_out_1,file_out_2);

	fout = fopen(file_out_1, "w");
	if (!fout){
		fprintf(stderr,"Error opening file = %s\n",file_out_1);
		return EXIT_FAILURE;
	}
	for (i = 0; i < n; i++) fprintf(fout, "%zu\n", iclass[i]);
	fclose(fout);

	printf(" K-means Cluster Indicators saved to file %s\n",file_out_1);

	fout = fopen(file_out_2, "w");
	if (!fout){
		fprintf(stderr,"Error opening file = %s\n",file_out_2);
		return EXIT_FAILURE;
	}
	for (i = 0; i < k; i++) {
		for (j = 0; j < p; j++) fprintf(fout, "%f ", means[i][j]);
		fprintf(fout, "\n");
	}
	fclose(fout);

	printf(" K-means Cluster Means saved to file %s\n",file_out_2);

	for (i = 0; i < k; i++)
		wss += w[i];

	printf("within sums of squares = %f \n", wss);


	FREE_VECTOR(w);
	FREE_VECTOR(nc);
	FREE_VECTOR(iclass);
	FREE_MATRIX(means);
	FREE_MATRIX(x);
	data_file=NULL;
	k_str=NULL;    

	get_seed(&seed1,&seed2);

	fout=fopen("random_kmeans.seed","w");
	fprintf(fout,"%d %d\n",seed1,seed2);
	fclose(fout);

	clock_t end = clock();
	printf("\n Total Execution time, taken by K-means Clustering algorithm, in seconds = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);

	return EXIT_SUCCESS;
}
