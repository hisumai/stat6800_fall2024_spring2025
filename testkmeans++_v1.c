/**
 * To compile, follow the steps sequentially.

 * gcc -c kmeans++.c -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -O3
 * gcc -c kmeans.c -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -O3
 * gcc -c util.c -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas  -O3
// gcc -o testkmeans++_v1 testkmeans++_v1.c kmeans.o kmeans++.o util.o -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -g -O3
 * gcc -o testkmeans++_v1 testkmeans++_v1.c data_IO.o kmeans.o kmeans++.o util.o -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -O3


 To execute: ./testkmeans++_v1 -d <Data File> -k < Integer >=1 for number of k-means Cluster>

 **/



#include<stdio.h>
#include<stdlib.h>
#include "util.h"
#include "kmeans.h"
#include <string.h>                                                                                        
#include "data_IO.h"
#define K 16 /* Number of k-means clusters or components.*/
#define MAX_LINE_LENGTH 1024


void kmeans_plusplus_best(double **x, size_t n, size_t p, size_t k,
        size_t greedy, double **centers, size_t numbest, size_t no_change);

/*
   void printMatrix(double **arr, int *nrow,int r, int *c, int tail);

   void printMatrix(double **arr, int *nrow,int r, int *c, int tail){
   if (!tail){
   for (int i = 0;i<(r);i++){
   for (int j = 0;j<(*c);j++){
   printf("%f ",arr[i][j]);
   }
   printf("\n");
   }
   }
   else {
   for (int i = (*nrow-1)-(r)+1;i<(*nrow);i++){
   for (int j = 0;j<(*c);j++){
   printf("%f ",arr[i][j]);
   }
   printf("\n");
   }
   }
   return;
   }
   */

int main(int argc, char *argv[]){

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
    //printf("input k = %zu , (int)k = %d\n",k,(int)k);

    /*
       char *endptr; // Pointer to track where the conversion stopped
    // Convert string to size_t
    k = (size_t)strtoull(k_str, &endptr, 10); // Base 10
    // Check for conversion errors
    if (endptr == k_str) {
    // No conversion was performed
    fprintf(stderr, "No digits were found in the string.\n");
    return EXIT_FAILURE;
    } else if (*endptr != '\0') {
    // There are remaining characters after the number
    fprintf(stderr, "Conversion stopped at: %s\n", endptr);
    }
    */


    double **x, **means, *w, wss = 0;
    //size_t n = 112420; //154*730;
    //size_t p = 3, 
    size_t n=0, p=0, i, j, *iclass, *nc;
    //, k = K;
    int ifault,row=0,col=0;
    unsigned int seed1, seed2;
    row = (int)n;col=(int)p;
    checkDim_file(data_file,&row,&col);
    //printf("Dimensions = Row = %d, Column = %d\n",row,col);
    n = (size_t)row; p = (size_t)col;
    printf("Dimensions = Row = %zu, Column = %zu\n",n,p);

    FILE *finp, *fout;

    finp = fopen("random_kmeans.seed", "r");
    fscanf(finp, "%u %u", &seed1, &seed2);
    fclose(finp);

    set_seed(seed1, seed2);

    MAKE_MATRIX(x, n, p);

    //finp = fopen("snedecorMural_Image_data.txt", "r");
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
    token = strtok(data_file,"./");
    if (token){
        strcpy(file_out_1,token);
        strcpy(file_out_2,token);
    }
    strcat(file_out_1, "_cluster.out");
    strcat(file_out_2, "_K-cluster_means.out");
	
	printf("%s %s\n",file_out_1,file_out_2);

    //fout = fopen("snedecorMural_Image_kmeans_cluster.out", "w");
    fout = fopen(file_out_1, "w");
	if (!fout){
		fprintf(stderr,"Error opening file = %s\n",file_out_1);
		return EXIT_FAILURE;
	}
    for (i = 0; i < n; i++) fprintf(fout, "%zu\n", iclass[i]);
    fclose(fout);

    printf(" K-means Cluster Indicators saved to file %s\n",file_out_1);

    //fout = fopen("snedecorMural_Image-means.out", "w");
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

    return EXIT_SUCCESS;
}
