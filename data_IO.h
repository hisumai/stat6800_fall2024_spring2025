// Header file used by data_IO.c source file.

//data_IO.h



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

#ifndef DATA_IO_H
#define DATA_IO_H

#include "header_files.h"
#include "constants1.h"

void checkDim_file(const char *file_path, int *r, int *c);

void checkDim(const char *file_path, int *r, int *c);

void createMatrix(const char *file_path,double **arr);

void createMatrix_file(const char* file_path, double **arr, int *r, int *c);

void printMatrix(double **arr, int *nrow,int r, int *c, int tail);

void printMatrix_col(double **arr, int r, int c, int ncol, int tail); // For transposed data mxn (where m<=n), and m = columns of data, and n = rows of data.

void printVector(double *arr,int *size);

void Copy_Matrix_Data(double **source, gsl_matrix *src, double **dest, gsl_matrix *destMat, int *r, int *c);

void copyVector(double *src, int *num_src, int start_src, double *dest, int *num_dest, int start_dest);

void gen_Diag_Mat(double **mat, int *r, int *c,int x);

void gen_Diag_Mat_gsl(gsl_matrix *mat, int *r, int *c,int x);

void printVector_gsl(gsl_vector *arr,int *size);

void printMatrix_gsl(gsl_matrix *arr, int *nrow,int r, int *c, int tail);

void chk_Unique(double **mat, int *r, int *c, int margin);

void generate_Matrix(double **mat, int r, int c,int x, double *par);

void free_int_ptr_var(int **var);

void free_dbl_ptr_var(double **var);

void free_1D_array(double *arr);

void free_2D_array(double **arr, int *r); 

double* create_1D_array(int *size);

//void create_2D_array(double ***arr, int *r, int *c);
double** create_2D_array(int *r, int *c);

void init_1D_array(double *arr, int *size);

void init_2D_array(double **arr, int *r, int *c);
//void init_2D_array(double **arr);

void fill_2D_array(double **arr, int *r, int *c, double x);

void fill_1D_array(double *arr, int *size, double x);

void save_file_1D_data(const char *str, void *arr, int *size, char ch);

void save_file_2D_data(const char *str, void **arr, int *r, int *c, char ch);

int* create_1D_int_array(int *size);
void free_1D_int_array(int *arr);
void init_1D_int_array(int *arr, int *size);
void print_int_Vector(int *arr,int *size);
void fill_1D_int_array(int *arr, int *r, int x);
void print_int_Matrix(int **arr, int *nrow,int r, int *c, int tail);
int** create_2D_int_array(int *r, int *c);
void free_2D_int_array(int **arr, int *r);
void init_2D_int_array(int **arr, int *r, int *c);
void fill_2D_int_array(int **arr, int *r, int *c, int x);

void save_file_dbl_2D_data(const char *str, double **arr, int *r, int *c);

void save_file_int_2D_data(const char *str, int **arr, int *r, int *c);

void extract_col(double **data, int r, int c, double *res, int res_size, int num_col);

 void extract_row(double **data, int r, int c, double *res, int res_size, int num_row);
 
 void update_filename(char *original, char *exclude, char *suffix, char *result);
 
 void save_file_dbl_2D_data_mode(const char *str, double **arr, int *r, int *c, int append);
 
 void save_file_1D_data_mode(const char *str, void *arr, int *size, char ch,int append);

 void save_file_string_data_mode(const char *file, char *str, int eol, int append);

 void print_value(double value);

 void print_value_file(double value,FILE *fp);

 void save_file_dbl_2D_data_new(const char *str, double **arr, int *r, int *c);

 void printMatrix_value(double **arr, int *nrow,int r, int *c, int tail);

 void save_file_1D_data_new(const char *str, void *arr, int *size, char ch);

 void printVector_value(double *arr,int *size);

 int contains_K_number(const char *str);

#endif

