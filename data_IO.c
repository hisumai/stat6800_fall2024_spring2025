
// To compile to .o object file:  gcc -c data_IO.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3 


/*
#include <stdio.h>
#include <stdlib.h>
#define MAX_LINE_LENGTH 1024
#include <unistd.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_cblas.h>
*/

#include "header_files.h"
#include "constants.h"
#include <ctype.h>

void checkDim_file(const char *file_path, int *r, int *c){


    FILE *fp1;
    fp1 = fopen(file_path,"r");
    if (fp1==NULL) {
        fprintf(stderr, "Error opening file: %s\n", file_path);
        return;
    }

    char line[MAX_LINE_LENGTH];
    int line_count = 0;
    int b = 0, count;
    double d1;
    char *token = NULL;  
    while (fgets(line, sizeof(line), fp1)) {
        count = 0;
        token = strtok(line," ,;\t\n");
        while (token!=NULL){  
            b = sscanf(line, "%lf", &d1);
            if (b>0){
                count += b;
                //printf("%d\n",b);

            }
            token = strtok(NULL," ,;\t\n");
        }
        *c = count;
        if (count>0) {line_count++;}    
    }
    *r = line_count;

    fclose(fp1);



    return;

}


void checkDim(const char *file_path, int *r, int *c){


    FILE *fp1;
    fp1 = fopen(file_path,"r");
    if (fp1==NULL) {
        fprintf(stderr, "Error opening file: %s\n", file_path);
        return;
    }

    char line[MAX_LINE_LENGTH];
    int line_count = 0;
    int b = 0;
    double d1,d2,d3;
    while (fgets(line, sizeof(line), fp1)) {

        b = sscanf(line, "%lf,%lf,%lf", &d1,&d2,&d3);
        if (b>0){
            *c = b;
            //printf("%d\n",b);
            line_count++;
        }
    }

    *r = line_count;

    fclose(fp1);



    return;

}

void createMatrix_file(const char* file_path, double **arr, int *r, int *c){

    FILE *fp1;
    fp1 = fopen(file_path,"r");
    if (fp1==NULL) {
        fprintf(stderr, "Error opening file: %s\n", file_path);
        return;
    }

    char line[MAX_LINE_LENGTH];
    int line_count = 0,count,b=0,str_count=0;
    //  int b = 0,count;
    double d1;
    char *token = NULL;
    //char str[MAX_LINE_LENGTH];
    while (fgets(line, sizeof(line), fp1)) {
        //str_count = sscanf(line,"%[ ^0-9]s",str);
        //printf("str_count = %d; str = %s\n",str_count,str);
        str_count = isalpha((unsigned char)*line);
        //printf("str_count = %d\n",str_count);	

        //	if (isalpha((unsigned char)*line)) {
        //      return 0; // Invalid character found
        // }

        if (!str_count){
            count = 0;
            token = strtok(line," ,;\t\n");                                                                      
            while (token!=NULL){
                //for (int j = 0;j<(*c);j++){
                //printf("token = %s\n",token);
                //b = sscanf(line, "%lf", &d1);
                b = sscanf(token,"%lf",&d1);

                //sscanf(token, "%lf", &arr[line_count][count]);
                //count++;
                if (b>0){
                    //printf("%f %d\n",d1,count);
                    arr[line_count][count]=d1;
                    count++;
                }
                //count++;
                token = strtok(NULL," ,;\t\n");
                if (count==(*c)){line_count++;break;}   
            }
            //line_count++;
            if (line_count==(*r)){break;}
            }
        }
        fclose(fp1);
        return;
    }


    void createMatrix(const char *file_path,double **arr){

        FILE *fp1;
        fp1 = fopen(file_path,"r");
        if (fp1==NULL) {
            fprintf(stderr, "Error opening file: %s\n", file_path);
            return;
        }

        char line[MAX_LINE_LENGTH];
        int line_count = 0;
        int b = 0;
        double d1,d2,d3;
        while (fgets(line, sizeof(line), fp1)) {

            b = sscanf(line, "%lf,%lf,%lf", &d1,&d2,&d3);
            if (b>0){
                arr[line_count][0] = d1;
                arr[line_count][1] = d2;
                arr[line_count][2] = d3;

                //printf("%d\n",b);
                line_count++;
            }
        }



        fclose(fp1);

        return;

    }

    void printMatrix(double **arr, int *nrow,int r, int *c, int tail){
		if (!nrow || !c || *nrow<=0 || r<=0 || *c<=0){
			fprintf(stderr,"Invalid Arguments to printMatrix function\n");
			return;
	} else {
		if (r>(*nrow)) r = *nrow;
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

    }
	
	// For transposed data mxn (where m<=n), and m = original columns of data, and n = original rows of data.
	void printMatrix_col(double **arr, int r, int c, int ncol, int tail){
		if (ncol<=0 || r<=0 || c<=0){
			fprintf(stderr,"Invalid Arguments to printMatrix_col function\n");
			return;
	} else {
		if (c>ncol) ncol=c;
        if (!tail){
            for (int i = 0;i<(r);i++){
                for (int j = 0;j<(c);j++){
                    printf("%f ",arr[i][j]);
                }
                printf("\n");
            }
        }
        else {
            for (int i = 0;i<r;i++){
                for (int j = (ncol-1)-c+1;j<(ncol);j++){
                    printf("%f ",arr[i][j]);
                }
                printf("\n");
            }
        }
        return;
	}

    }
	
    void printVector(double *arr,int *size){
        for (int i = 0;i<(*size);i++){
            printf("%f ",arr[i]);
        }
        printf("\n");
        return;

    }

    void Copy_Matrix_Data(double **source, gsl_matrix *src, double **dest, gsl_matrix *destMat, int *r, int *c){

        if ((source==NULL && src==NULL) || (dest==NULL && destMat==NULL)){
            printf("Both Source and Destination Matrices cannot be Empty or NULL Matrices. Wrong Input. Exit Failure\n");
            return;
        }

        if (source!=NULL){

            if (dest !=NULL){
                for (int i = 0;i<(*r);i++){
                    for (int j = 0; j<(*c);j++){
                        dest[i][j] = source[i][j];
                    }
                }
            }

            if (destMat!=NULL){
                for (int i = 0;i<(*r);i++){
                    for (int j = 0; j<(*c);j++){
                        gsl_matrix_set(destMat,i,j,source[i][j]);

                    }
                }

            }

        }

        if (src!=NULL){

            if (dest !=NULL){
                for (int i = 0;i<(*r);i++){
                    for (int j = 0; j<(*c);j++){
                        dest[i][j] = gsl_matrix_get(src,i,j);
                    }
                }
            }
            if (destMat!=NULL){
                for (int i = 0;i<(*r);i++){
                    for (int j = 0; j<(*c);j++){
                        gsl_matrix_set(destMat,i,j,gsl_matrix_get(src,i,j));
                    }
                }
            }


        }


        return;

    }

    void copyVector(double *src, int *num_src, int start_src, double *dest, int *num_dest, int start_dest){


        if (*num_src<=*num_dest){
            for (int i = start_src;i<(*num_src);i++){
                //printf("start_dest = %d , i = %d \n",start_dest,i);
                dest[start_dest]=src[i];
                start_dest++;
            }
        }
        else{
            for (int i = start_dest;i<(*num_dest);i++){
                dest[i]=src[start_src];
                start_src++;
            }
        }
        return;
    }


    void gen_Diag_Mat(double **mat, int *r, int *c,int x){
        if (*r != *c){
            printf("Unequal Rows vs Columns; Matrix has to be Square Matrix.\n");
            return;
        }
        for (int i = 0;i<(*r);i++){
            for (int j = 0;j<(*c);j++){
                if (i==j){
                    mat[i][j] = x;
                } else {
                    mat[i][j] = 0;
                }  
            }

        }
        return;

    }

    void gen_Diag_Mat_gsl(gsl_matrix *mat, int *r, int *c,int x){
        if (*r != *c){
            printf("Unequal Rows vs Columns; Matrix has to be Square Matrix.\n");
            return;
        }
        for (int i = 0;i<(*r);i++){
            for (int j = 0;j<(*c);j++){
                if (i==j){
                    gsl_matrix_set(mat,i,j, x);
                } else {
                    gsl_matrix_set(mat,i,j, 0);
                }  
            }

        }
        return;
    }

    void printVector_gsl(gsl_vector *arr,int *size){
        for (int i = 0;i<(*size);i++){
            printf("%f ",gsl_vector_get(arr,i));
        }
        printf("\n");
        return;

    }

    void printMatrix_gsl(gsl_matrix *arr, int *nrow,int r, int *c, int tail){
        if (!tail){
            for (int i = 0;i<(r);i++){
                for (int j = 0;j<(*c);j++){
                    printf("%f ",gsl_matrix_get(arr,i,j));
                }
                printf("\n");
            }
        }
        else {
            for (int i = (*nrow-1)-(r)+1;i<(*nrow);i++){
                for (int j = 0;j<(*c);j++){
                    printf("%f ",gsl_matrix_get(arr,i,j));
                }
                printf("\n");
            }
        }
        return;

    }

    // Check Unique Values in a 2d matrix.
    void chk_Unique(double **mat, int *r, int *c, int margin){
        // margin = 0 : Row-wise check of common values;
        // margin = 1 : Column-wise check of common values;

        //int chkRow, sumRow=0, chkCol, sumCol = 0;

        printf("Dimensions of Input Matrix : Row= = %d and Columns = %d\n",*r, *c);

        if (!margin){
            int chkRow, sumRow=0;
            for (int i = 0;i<(*r);i++){
                chkRow=0;
                for (int j = 0;j<(*c)-1;j++){
                    for (int k = j+1;k<(*c);k++){
                        if (mat[i][j]==mat[i][k]){
                            //printf("Common Values in Row = %d are %f\n",i,mat[i][j]);
                            chkRow++;
                        }
                    }
                }
                //printf("Number of Common Values in Row = %d\n",chkRow);
                sumRow += chkRow;
            }

            printf("Total Number of Common Values Row-wise = %d\n",sumRow);
        }
        else {
            int chkCol, sumCol = 0;
            for (int i = 0;i<(*c);i++){
                chkCol=0;
                for (int j = 0;j<(*r)-1;j++){
                    for (int k = j+1;k<(*r);k++){
                        if (mat[j][i]==mat[k][i]){
                            //printf("Common Values in Column = %d are %f\n",i,mat[j][i]);
                            chkCol++;
                        }
                    }
                }
                printf("Number of Common Values in (Column=%d) = %d\n",i,chkCol);
                sumCol += chkCol;
            }

            //printf("Total Number of Common Values Row-wise = %d\n",sumRow);
            printf("Total Number of Common Values Column-wise = %d\n",sumCol);
        }

        return;

    }

    void generate_Matrix(double **mat, int r, int c,int x, double *par){
        if (r != c){
            printf("Unequal Rows vs Columns; Matrix has to be Square Matrix.\n");
            return;
        }
        for (int i = 0;i<(r);i++){
            for (int j = 0;j<(c);j++){
                if (i==j){
                    mat[i][j] = x;
                } else {
                    if (par==NULL){
                        mat[i][j]=0;
                    }
                    else {    
                        mat[i][j] = ((i==0 && j==1)||(i==1 && j==0))?(par[i+j-1]):(((i==0 && j==2)||(i==2 && j==0))?(par[i+j-1]):(((i==1 && j==2)||(i==2 && j==1))?(par[i+j-1]):(0)));
                    }
                }  
            }

        }




        return;

    }

    void free_int_ptr_var(int **var){
        *var=NULL;
        return;


    }

    void free_dbl_ptr_var(double **var){
        *var=NULL;
        return;
    }

    /*
       printf("Before: ptr = %p\n", (void *)ptr); // Print the address of a
       printf("Value pointed to by ptr: %d\n", *ptr); // Print the value of a

       free_ptr(&ptr); // Pass the address of ptr
       printf("After: ptr = %p\n", (void *)ptr); // Should print NULL

    // Attempting to dereference ptr after it has been set to NULL would be unsafe
    // printf("After: ptr value= %d\n", *ptr); // This line would cause undefined behavior
    */


    void free_1D_array(double *arr){
        free(arr);
        arr=NULL;
        return;
    }

    void free_2D_array(double **arr, int *r){
        if (arr == NULL || r == NULL) {
            return; // Check for NULL pointers
        } else {
            for (int i = 0;i<(*r);i++){
                free(arr[i]);
                arr[i]=NULL;
            }
            free(arr);
            arr=NULL;
            return;
        }
    }

    double* create_1D_array(int *size){
        double* arr = malloc(sizeof(double)*(*size));
        if (arr==NULL){
            printf("1D-pointer NULL; Memory allocation error; Exit Failure\n");
            return NULL;
        }

        return arr;
    }

    /*
       void create_2D_array(double ***arr, int *r, int *c){
     *arr = malloc((*r) * sizeof(double *));
     if (*arr==NULL){
     printf("2D pointer NULL; Memory allocation error; Exit Failure\n");
     return;
     }
     for (int i = 0; i < (*r); i++) {
     (*arr)[i] = malloc((*c) * sizeof(double));
     if ((*arr)[i]==NULL){
     printf("2d array Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
     return;
     }
     }
     return;
     }
     */

    double** create_2D_array(int *r, int *c){
        double **arr = malloc((*r) * sizeof(double *));
        if (arr==NULL){
            printf("2D pointer NULL; Memory allocation error; Exit Failure\n");
            return NULL;
        }
        for (int i = 0; i < (*r); i++) {
            arr[i] = malloc((*c) * sizeof(double));
            if (arr[i]==NULL){
                printf("2D array Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
                //fprintf(stderr, "Memory allocation error for Row %d; Exiting failure\n", i);
                free_2D_array(arr,&i);

                //return NULL;
                //free_2D_array(arr,&i);
                // for (int j = 0;j<i;j++){
                //     free(arr[j]);
                //     arr[j]=NULL;
                // }
                // free(arr);
                // arr=NULL;

                return NULL;    
            }

        }

        return arr;
    }


    void init_1D_array(double *arr, int *size){
        memset(arr,0,(*size)*sizeof(double));
        return;
    }

    void init_2D_array(double **arr, int *r, int *c){
        // void init_2D_array(double **arr){
        //memset(arr,0,(*r)*(*c)*sizeof(double));
        //memset(arr,0,sizeof(arr)*sizeof(double));
        for (int i = 0;i<(*r);i++){
            memset(arr[i],0,(*c)*sizeof(double));
        }
        return;
    }


    void fill_2D_array(double **arr, int *r, int *c, double x){
        //memset(arr,x,sizeof(arr));
        //memset(arr,x,(*r)*(*c)*sizeof(double));
        for (int i = 0;i<(*r);i++){
            for (int j = 0;j<(*c);j++){
                arr[i][j] = x;
            }
        }
        return;
    }

    void fill_1D_array(double *arr, int *size, double x){
        for (int i = 0;i<(*size);i++){
            arr[i] = x;
        }
        return;
    }

    void save_file_1D_data(const char *str, void *arr, int *size, char ch){
        FILE *fp = fopen(str,"w");
        if (fp==NULL){
            fprintf(stderr, "Error opening file %s:\n", str);
            return;
        }
        if (ch=='i'){
            int *a = (int*)arr;
            for (int i = 0;i<(*size);i++){
                fprintf(fp,"%d ",a[i]);
            }
            fprintf(fp,"\n");
            a=NULL;	
        }
        else if (ch=='d'){
            double *a = (double*)arr;
            for (int i = 0;i<(*size);i++){
                fprintf(fp,"%f ",a[i]);
            }
            fprintf(fp,"\n");	
            a = NULL;	
        }
        else {
            printf("Invalid Data Format\n");
        }

        fclose(fp);
        return;
    }

    void save_file_2D_data(const char *str, void **arr, int *r, int *c, char ch){
        FILE *fp = fopen(str,"w");
        if (fp==NULL){
            fprintf(stderr, "Error opening %s file:\n",str);
            return;
        }
        if (ch=='i'){
            int **ar = (int **)arr;
            for (int i = 0;i<(*r);i++){
                for (int j = 0;j<(*c);j++){
                    fprintf(fp,"%d ",ar[i][j]);
                }
                fprintf(fp,"\n");
            }
            free_int_ptr_var(ar);	
        }
        else if (ch=='d'){
            double **ar = (double **)arr;
            for (int i = 0;i<(*r);i++){
                for (int j = 0;j<(*c);j++){
                    fprintf(fp,"%f ",ar[i][j]);
                }
                fprintf(fp,"\n");
            }
            *ar=NULL;
            //free_dbl_ptr_var(ar);	
        }
        else {
            printf("Invalid Data Format\n");
        }

        fclose(fp);
        return;
    }


    int* create_1D_int_array(int *size){
        int *arr = malloc((*size) * sizeof(int));
        if (arr==NULL){
            printf("1D int pointer NULL; Memory allocation error; Exit Failure\n");
            return NULL;
        }
        return arr;
    }

    void free_1D_int_array(int *arr){
        free(arr);
        arr=NULL;
        return;
    }

    void init_1D_int_array(int *arr, int *size){
        memset(arr,0,(*size)*sizeof(int));
        return;
    }

    void print_int_Vector(int *arr,int *size){
        for (int i = 0;i<(*size);i++){
            printf("%d ",arr[i]);
        }
        printf("\n");
        return;

    }

    void fill_1D_int_array(int *arr, int *r, int x){
        for (int i = 0;i<(*r);i++){
            arr[i] = x;
        }
        return;
    }

    void free_2D_int_array(int **arr, int *r){
        if (arr == NULL || r == NULL) {
            return; // Check for NULL pointers
        } else {
            for (int i = 0;i<(*r);i++){
                free(arr[i]);
                arr[i]=NULL;
            }
            free(arr);
            arr=NULL;
            return;
        }
    }


    int** create_2D_int_array(int *r, int *c){
        int **arr = malloc((*r) * sizeof(int *));
        if (arr==NULL){
            printf("2D int pointer NULL; Memory allocation error; Exit Failure\n");
            return NULL;
        }
        for (int i = 0; i < (*r); i++) {
            arr[i] = malloc((*c) * sizeof(int));
            if (arr[i]==NULL){
                printf("2D int array Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
                free_2D_int_array(arr,&i);
                return NULL;    
            }

        }

        return arr;
    }



    void init_2D_int_array(int **arr, int *r, int *c){
        for (int i = 0;i<(*r);i++){
            memset(arr[i],0,(*c)*sizeof(int));
        }
        return;
    }


    void fill_2D_int_array(int **arr, int *r, int *c, int x){

        for (int i = 0;i<(*r);i++){
            for (int j = 0;j<(*c);j++){
                arr[i][j] = x;
            }
        }
        return;
    }

    void print_int_Matrix(int **arr, int *nrow,int r, int *c, int tail){
        if (!tail){
            for (int i = 0;i<(r);i++){
                for (int j = 0;j<(*c);j++){
                    printf("%d ",arr[i][j]);
                }
                printf("\n");
            }
        }
        else {
            for (int i = (*nrow-1)-(r)+1;i<(*nrow);i++){
                for (int j = 0;j<(*c);j++){
                    printf("%d ",arr[i][j]);
                }
                printf("\n");
            }
        }
        return;

    }


    void save_file_dbl_2D_data(const char *str, double **arr, int *r, int *c){
        FILE *fp = fopen(str,"w");
        if (fp==NULL){
            fprintf(stderr, "Error opening %s file:\n",str);
            return;
        }
        for (int i = 0;i<(*r);i++){
            for (int j = 0;j<(*c);j++){
                fprintf(fp,"%f ",arr[i][j]);
            }
            fprintf(fp,"\n");
        }
        //*ar=NULL;
        //free_dbl_ptr_var(ar);	

        fclose(fp);
        return;
    }

    void save_file_int_2D_data(const char *str, int **arr, int *r, int *c){
        FILE *fp = fopen(str,"w");
        if (fp==NULL){
            fprintf(stderr, "Error opening %s file:\n",str);
            return;
        }
        for (int i = 0;i<(*r);i++){
            for (int j = 0;j<(*c);j++){
                fprintf(fp,"%d ",arr[i][j]);
            }
            fprintf(fp,"\n");
        }
        fclose(fp);
        return;    
    }

    void extract_col(double **data, int r, int c, double *res, int res_size, int num_col){
        if (num_col>=c){
            fprintf(stderr, "Wrong Column Number\n");
            return;
        } else {
            int nrow = (res_size<=r)?(res_size):(r);
            for (int i = 0;i<nrow;i++){
                res[i] = data[i][num_col];
            }
            return;
        }
    }

    void extract_row(double **data, int r, int c, double *res, int res_size, int num_row){
        if (num_row>=r){
            fprintf(stderr, "Wrong Row Number\n");
            return;
        } else {
            int ncol = (res_size<=c)?(res_size):(c);
            for (int j = 0;j<ncol;j++){
                res[j] = data[num_row][j];
            }
            return;
        }
    }

    void update_filename(char *original, char *exclude, char *suffix, char *result){


        if (exclude){
            // Find the position of "exclude" string in the original
            const char* pos = strstr(original, exclude);
            if (pos != NULL) {
                // Calculate the length of the substring to extract
                size_t length = pos - original;
                // Allocate memory for the extracted substring
                //char* extracted = (char*)malloc(length + 1);
                //if (extracted == NULL) {
                //    fprintf(stderr,"Memory allocation failed.\n");
                //    return;
                //}
                // Copy the substring
                strncpy(result, original, length);
                result[length] = '\0'; // Null-terminate the string
                // Combine extracted substring with suffix
                //char result[512];
                //snprintf(result, sizeof(result), "%s_%s", extracted, suffix);
                // Concatenate the suffix
                strcat(result, "_");
                strcat(result, suffix);
                //printf("Resulting string: %s\n", result);
                // Free the allocated memory
                //free(extracted);
                //extracted = NULL;
            } 
            else {
                // If exclude is not found, just copy the original filename and append the suffix
                strcpy(result, original);
                strcat(result, "_");
                strcat(result, suffix);
            }
        } else {
            // If exclude is NULL or "", avoid using strstr() and just copy the original filename and append the suffix
            strcpy(result, original);
            strcat(result, "_");
            strcat(result, suffix);
        }
        return;
    }

    void save_file_dbl_2D_data_mode(const char *str, double **arr, int *r, int *c, int append){
        char mode[5];
        if (append){
            strcpy(mode,"a+");
        } else {
            strcpy(mode,"w+");
        }
        FILE *fp = fopen(str,mode);
        if (fp==NULL){
            fprintf(stderr, "Error opening %s file:\n",str);
            return;
        }
        for (int i = 0;i<(*r);i++){
            for (int j = 0;j<(*c);j++){
                fprintf(fp,"%f ",arr[i][j]);
            }
            fprintf(fp,"\n");
        }
        //*ar=NULL;
        //free_dbl_ptr_var(ar);	

        fclose(fp);
        return;
    }

    void save_file_1D_data_mode(const char *str, void *arr, int *size, char ch,int append){
        char mode[5];
        if (append){
            strcpy(mode,"a+");
        } else {
            strcpy(mode,"w+");
        }
        FILE *fp = fopen(str,mode);
        if (fp==NULL){
            fprintf(stderr, "Error opening file %s:\n", str);
            return;
        }
        if (ch=='i'){
            int *a = (int*)arr;
            for (int i = 0;i<(*size);i++){
                fprintf(fp,"%d ",a[i]);
            }
            fprintf(fp,"\n");
            a=NULL;	
        }
        else if (ch=='d'){
            double *a = (double*)arr;
            for (int i = 0;i<(*size);i++){
                fprintf(fp,"%f ",a[i]);
            }
            fprintf(fp,"\n");	
            a = NULL;	
        }
        else {
            printf("Invalid Data Format\n");
        }

        fclose(fp);
        return;
    }

    void save_file_string_data_mode(const char *file, char *str, int eol, int append){
        char mode[5];
        if (append){
            strcpy(mode,"a+");
        } else {
            strcpy(mode,"w+");
        }
        FILE *fp = fopen(file,mode);
        if (fp==NULL){
            fprintf(stderr, "Error opening file %s:\n", str);
            return;
        }
        fprintf(fp,"%s",str);
        if (eol){fprintf(fp,"\n");}
        fclose(fp);
        return;
    }


    void print_value(double value) {
        // Define thresholds for close to zero and close to one
        const double epsilon = 1e-6; // Threshold for close to zero
        const double one_threshold = 1e-6; // Threshold for close to one
        if (fabs(value) < epsilon) {
            // Value is too close to zero, use scientific notation
            printf("%e\n", value);
        } else if (value > 1.0 - one_threshold && value < 1.0 + one_threshold) {
            // Value is too close to one, use %g to avoid unnecessary precision
            printf("%0.100g\n", value);
        } else if (fabs(value - 1.0) < one_threshold) {
            // Value is too close to one, use %g to avoid unnecessary precision
            printf("%g\n", value);
        } else {
            // Use %f for normal values
            printf("%f\n", value);
        }
        return;
    }
	
	void print_value_file(double value,FILE *fp) {
        // Define thresholds for close to zero and close to one
        const double epsilon = 1e-6; // Threshold for close to zero
        const double one_threshold = 1e-6; // Threshold for close to one
        if (fabs(value) < epsilon) {
            // Value is too close to zero, use scientific notation
            fprintf(fp,"%e ", value);
        } else if (value > 1.0 - one_threshold && value < 1.0 + one_threshold) {
            // Value is too close to one, use %g to avoid unnecessary precision
            fprintf(fp,"%0.100g ", value);
        } else if (fabs(value - 1.0) < one_threshold) {
            // Value is too close to one, use %g to avoid unnecessary precision
            fprintf(fp,"%g ", value);
        } else {
            // Use %f for normal values
            fprintf(fp,"%f ", value);
        }
        return;
    }
	
	void save_file_dbl_2D_data_new(const char *str, double **arr, int *r, int *c){
        FILE *fp = fopen(str,"w");
        if (fp==NULL){
            fprintf(stderr, "Error opening %s file:\n",str);
            return;
        }
        for (int i = 0;i<(*r);i++){
            for (int j = 0;j<(*c);j++){
                print_value_file(arr[i][j],fp);
            }
            fprintf(fp,"\n");
        }
        //*ar=NULL;
        //free_dbl_ptr_var(ar);	

        fclose(fp);
        return;
    }
	
	// Included on Aug 21, 2025. (Print Matrix of Double Values with Precision).
	void printMatrix_value(double **arr, int *nrow,int r, int *c, int tail){
        if (!tail){
            for (int i = 0;i<(r);i++){
                for (int j = 0;j<(*c);j++){
                    //printf("%f ",arr[i][j]);
					print_value_file(arr[i][j],stdout);
                }
                printf("\n");
            }
        }
        else {
            for (int i = (*nrow-1)-(r)+1;i<(*nrow);i++){
                for (int j = 0;j<(*c);j++){
                    //printf("%f ",arr[i][j]);
					print_value_file(arr[i][j],stdout);
                }
                printf("\n");
            }
        }
        return;

    }
	
	// Updated 28, 2025.
	void save_file_1D_data_new(const char *str, void *arr, int *size, char ch){
        FILE *fp = fopen(str,"w");
        if (fp==NULL){
            fprintf(stderr, "Error opening file %s:\n", str);
            return;
        }
        if (ch=='i'){
            int *a = (int*)arr;
            for (int i = 0;i<(*size);i++){
                fprintf(fp,"%d ",a[i]);				
            }
            fprintf(fp,"\n");
            a=NULL;	
        }
        else if (ch=='d'){
            double *a = (double*)arr;
            for (int i = 0;i<(*size);i++){
                //fprintf(fp,"%f ",a[i]);
				print_value_file(a[i],fp);
            }
            fprintf(fp,"\n");	
            a = NULL;	
        }
        else {
            printf("Invalid Data Format\n");
        }

        fclose(fp);
        return;
    }
	
	// Updated 28, 2025.
	void printVector_value(double *arr,int *size){
        for (int i = 0;i<(*size);i++){
            print_value_file(arr[i],stdout);
        }
        printf("\n");
        return;

    }

// Code to check for pattern "_K_<component-value>" in string (filenames). Updated on Oct 08, 2025.
int contains_K_number(char *str) {
    char *ptr = str;
    while ((ptr = strstr(ptr, "_K_")) != NULL) {
        // Found "_K_", now check if it's followed by a number >= 1
        ptr += 3; // Move past "_K_"

        if (*ptr == '\0') { // "_K_" is at the end of the string
            return 0;
        }

        // Check if the character after "_K_" is a digit
        if (!isdigit(*ptr)) {
            ptr++; // Move to the next character and continue searching
            continue;
        }

        // Check if the number is valid (e.g., not "0")
        if (*ptr == '0' && (ptr[1] == '\0' || !isdigit(ptr[1]))) {
            ptr++; // Move to the next character and continue searching
            continue;
        }

        // Advance ptr while it's a digit
        //char *num_start = ptr;
        while (*ptr != '\0' && isdigit(*ptr)) {
            ptr++;
        }

        // If we reached here, we found "_K_<number>" where number >= 1
        return 1;
    }
    return 0; // Pattern not found
}



