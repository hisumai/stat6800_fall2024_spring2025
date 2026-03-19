// C Code to generate Cluster Indicator Matrix based on Means or Median or Mode Metric, and saving the matrix to original image dimensions (width/height), using the Weighted Probability Matrix and Parameter Estimates from the EM algorithm.   

// Here, memory allocation and deallocation is done by functions declared in <array_sep25.h> header file.

/*

   To compile:

   gcc -c data_IO.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

   gcc -o cluster_mat cluster_mat.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

// For Debubbing gnu pr valgrind
gcc -o cluster_mat cluster_mat.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g


To execute: ./cluster_mat -d <Row (or,Height)> <Col (or,Width)> -m <Metrics_Output_File_Name Path> -e <Probability_Matrix_file> -i <Data_File>



*/

#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include <png.h>
//#include "compute.h"
#include "array_sep25.h" /* Shared by Prof. Maitra in Sep 2025, providing function/MACRO definitions for dynamically
							allocating and deallocating data structures in code.*/

#define MIN(a, b) ((a) < (b) ? (a) : (b)) // Cited from <Kumaraswamy.h> file.


/*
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
   */

double max_ind(double *arr, int *size);
void identify_cluster(int *ind, double **pmat, int *p_row, int *p_col);
void cluster_matrix(int **clu, int *clu_r, int *clu_c, int *ind, int *size);
void identify_metric_cluster(double *ind, double **pmat, int *p_row, int *p_col, double **metric, int rgb);
void cluster_metric_matrix(double **clu, int *clu_r, int *clu_c, double *ind, int *size);

/*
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

   void free_2D_int_array(int **arr, int *r){
   for (int i = 0;i<(*r);i++){
   free(arr[i]);
   arr[i]=NULL;
   }
   free(arr);
   arr=NULL;
   return;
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
*/

double max_ind(double *arr, int *size){
	double max=-1.0;
	for (int i = 0;i<(*size);i++){
		if (arr[i]>max){max=arr[i];}
	}
	return max;
}

void identify_cluster(int *ind, double **pmat, int *p_row, int *p_col){
	double m=0.0;
	for (int i = 0;i<(*p_row);i++){
		m = max_ind(pmat[i],p_col);
		for (int j = 0;j<(*p_col);j++){
			if (pmat[i][j]==m){
				ind[i] = j+1;
			}
		}
	}
	return;
}  

void cluster_matrix(int **clu, int *clu_r, int *clu_c, int *ind, int *size){

	int count = -1;
	for (int j = 0;j<(*clu_c);j++){
		for (int i = 0;i<(*clu_r);i++){
			clu[i][j] = ind[++count];
		}
		if (count>=(*size)){break;}
	}

	return;
}

void identify_metric_cluster(double *ind, double **pmat, int *p_row, int *p_col, double **metric, int rgb){
	double m=0.0;
	for (int i = 0;i<(*p_row);i++){
		m = max_ind(pmat[i],p_col);
		for (int j = 0;j<(*p_col);j++){
			if (pmat[i][j]==m){ind[i]=metric[j][rgb-1];}
		}
	}
	return;
}

void cluster_metric_matrix(double **clu, int *clu_r, int *clu_c, double *ind, int *size){
	int count = 0;
	for (int j = 0;j<(*clu_c);j++){
		for (int i = 0;i<(*clu_r);i++){
			clu[i][j] = ind[count++];
		}
		if (count>=(*size)){break;}
	}
	return;
}	


// Function to change from scale (0,1) to (0,255).
int get_pixel_value(double val,int oldMin,int oldMax,int newMin,int newMax){
	return ((((val-oldMin)*(newMax-newMin))/(oldMax-oldMin)) + newMin);	
}

// Function to change from scale (0,1) to (0,255), based on code in <codes/mainPNGcq1.c> file shared by Prof. Maitra <Sep'25>
int get_pixel_value_new(double val){
	return MIN(round(257*val)-1,255);
}


// [NOT USED as on Sep 22, 2025] Function to write cluster indicator Matrix of image dimensions into a png image file.
void write_clust_ind_png_file(int **arr, int r, int c, int img_row, int img_col, char *file, double **metric){

	if ((img_row*img_col)!=r || !arr){
		fprintf(stderr,"Wrong Image dimension arguments %d,%d,%d OR, Wrong or NULL data input\n",img_row,img_col,r);
		//fprintf(stderr,"Wrong Image dimension arguments %d,%d,%d\n",img_row,img_col,r);
		return;
	} else {

		// Allocate memory for image data
		png_bytep *row_pointers = (png_bytep *)malloc(sizeof(png_bytep) * img_row);
		for (int y = 0; y < img_row; y++) {
			row_pointers[y] = (png_byte *)malloc(sizeof(png_byte) * img_col * c);
		}


		for (int i = 0;i<img_col;i++){
			for (int j = 0;j<img_row;j++){
				for (int k = 0;k<c;k++){
					//row_pointers[j][i*c+k] = (png_byte)arr[img_row*i + j][k];
					//printf("i=%d,j=%d,k=%d,arr[%d][%d]=%d,metric[arr[%d][%d]][%d]=%f\n",i,j,k,j,i,arr[j][i]-1,j,i,k,metric[arr[j][i]-1][k]); 
					row_pointers[j][i*c+k] = (png_byte)get_pixel_value(metric[arr[j][i]-1][k],0,1,0,255); 			
					//printf("row_pointers[%d][%d] = %d\n",j,i*c+k,arr[img_row*i + j][k]);
				}
			}
		}


		// Create PNG file
		FILE *png_file = fopen(file, "wb");
		if (!png_file) {
			fprintf(stderr, "Error creating output file\n");
			return;
		}
		png_structp png_ptr = png_create_write_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
		if (!png_ptr) {
			fprintf(stderr, "png_create_write_struct failed\n");
			return;
		}
		png_infop info_ptr = png_create_info_struct(png_ptr);
		if (!info_ptr) {
			fprintf(stderr, "png_create_info_struct failed\n");
			png_destroy_write_struct(&png_ptr, NULL);
			return;
		}
		if (setjmp(png_jmpbuf(png_ptr))) {
			fprintf(stderr, "Error during PNG creation\n");
			png_destroy_write_struct(&png_ptr, &info_ptr);
			return;
		}
		png_init_io(png_ptr, png_file);
		png_set_IHDR(png_ptr, info_ptr, img_col, img_row,
			     8, PNG_COLOR_TYPE_RGB, PNG_INTERLACE_NONE,
			     PNG_COMPRESSION_TYPE_DEFAULT, PNG_FILTER_TYPE_DEFAULT); //Bit depth: 8 (Correct); Bit Depth: 16 (Wrong; splits into two parts)
		png_write_info(png_ptr, info_ptr);
		png_write_image(png_ptr, row_pointers);
		png_write_end(png_ptr, NULL);

		// Free up Memory
		for (int y = 0; y < img_row; y++) {
			free(row_pointers[y]);
		}
		free(row_pointers);
		png_destroy_write_struct(&png_ptr, &info_ptr);
		fclose(png_file);

		printf("Successfully created (WidthxHeight) %dx%d PNG image file <%s>\n", img_col, img_row,file);



		return;
	}
}




// Writing to PNG Image from Cluster Metric Matrix of Red, Green  and Blue.
void write_png_file(double **red, double **green, double **blue, int r, int c, int img_row, int img_col, char *file){
	
	//if ((img_row*img_col)!=r || (!arr && !ar && !ind)){
	
	if ((img_row*img_col)!=r){
		//fprintf(stderr,"Wrong Image dimension arguments %d,%d,%d OR, Wrong or NULL data input\n",img_row,img_col,r);
		fprintf(stderr,"Wrong Image dimension arguments %d,%d,%d\n",img_row,img_col,r);
		return;
	} else {

		// Allocate memory for image data
		png_bytep *row_pointers = (png_bytep *)malloc(sizeof(png_bytep) * img_row);
		for (int y = 0; y < img_row; y++) {
			row_pointers[y] = (png_byte *)malloc(sizeof(png_byte) * img_col * c);
		}

		//if (arr){
		for (int i = 0;i<img_col;i++){
			for (int j = 0;j<img_row;j++){
				for (int k = 0;k<c;k++){
					if (k==0){
						//row_pointers[j][i*c+k] = (png_byte)get_pixel_value(red[img_row*i + j][0],0,1,0,255);
						//row_pointers[j][i*c+k] = (png_byte)get_pixel_value(red[j][i],0,1,0,255);
						row_pointers[j][i*c+k] = (png_byte)get_pixel_value_new(red[j][i]);
					} else if (k==1){
						//row_pointers[j][i*c+k] = (png_byte)get_pixel_value(green[j][i],0,1,0,255);
						row_pointers[j][i*c+k] = (png_byte)get_pixel_value_new(green[j][i]);
					} else {
						//row_pointers[j][i*c+k] = (png_byte)get_pixel_value(blue[j][i],0,1,0,255);
						row_pointers[j][i*c+k] = (png_byte)get_pixel_value_new(blue[j][i]);
					}
					//printf("row_pointers[%d][%d] = %d\n",j,i*c+k,get_pixel_value(arr[img_row*i + j][k],0,1,0,255));
				}
			}
		}
		//}

		// Create PNG file
		FILE *png_file = fopen(file, "wb");
		if (!png_file) {
			fprintf(stderr, "Error creating output file\n");
			return;
		}
		png_structp png_ptr = png_create_write_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
		if (!png_ptr) {
			fprintf(stderr, "png_create_write_struct failed\n");
			return;
		}
		png_infop info_ptr = png_create_info_struct(png_ptr);
		if (!info_ptr) {
			fprintf(stderr, "png_create_info_struct failed\n");
			png_destroy_write_struct(&png_ptr, NULL);
			return;
		}
		if (setjmp(png_jmpbuf(png_ptr))) {
			fprintf(stderr, "Error during PNG creation\n");
			png_destroy_write_struct(&png_ptr, &info_ptr);
			return;
		}
		png_init_io(png_ptr, png_file);
		png_set_IHDR(png_ptr, info_ptr, img_col, img_row,
			     8, PNG_COLOR_TYPE_RGB, PNG_INTERLACE_NONE,
			     PNG_COMPRESSION_TYPE_DEFAULT, PNG_FILTER_TYPE_DEFAULT); //Bit depth: 8 (Correct); Bit Depth: 16 (Wrong; splits into two parts)
		png_write_info(png_ptr, info_ptr);
		png_write_image(png_ptr, row_pointers);
		png_write_end(png_ptr, NULL);

		// Free up Memory
		for (int y = 0; y < img_row; y++) {
			free(row_pointers[y]);
		}
		free(row_pointers);
		png_destroy_write_struct(&png_ptr, &info_ptr);
		fclose(png_file);

		printf("Successfully created (WidthxHeight) %dx%d PNG image file <%s>\n", img_col, img_row,file);



		return;
	}
}

// Function to compute the cluster means from EM algorithm, based on GMM Model. [Previously, used, not required now]. \mu_g = \sum_{i=1}^{n}pi_{i,g}*x_i/sum_{i=1}^{n}{pi_{i,g}}; and \mu-bar=\sum_{g=1}^{K}\pi_g*\mu_g
/*void cluster_means_EM(double **data, int r, int c, double **par, int rpar, double **pmat, double **clust_means){
	double **res = create_2D_array(&r,&c),sum1, sum2;
	for (int i = 0;i<rpar;i++){
		kumaraCdfMatrix_MLE(data, &r, &c,res, &par[i][0], 3, &par[i][3],3);
		norm_Inv_Matrix_MLE(&r, &c,res);
		sum2=0;
		for (int j = 0;j<r;j++){
			sum2 += pmat[j][i];
		}
		for (int k = 0;k<c;k++){
			sum1=0;	
			for (int j = 0;j<r;j++){
				//sum1 += pmat[j][i]*res[j][k];
				sum1 += pmat[j][i]*data[j][k];
			}
			clust_means[i][k] = sum1/sum2;
			clust_means[i][k] = (clust_means[i][k]*257.0-1.0)/255.0;	
		}
		init_2D_array(res,&r,&c);
	}

	//Free Memory
	free_2D_array(res,&r);
	return;	
}*/

// Main function
int main(int argc, char *argv[]){
	clock_t begin = clock();
	if (argc != 10) {
		fprintf(stderr, "Usage: %s -d <Row (or,Height)> <Col (or,Width)> -m <Metrics_Output_File_Name Path> -e <Probability_Matrix_file> -i <Data_File>\n", argv[0]);
		return EXIT_FAILURE;
	}

	char *metric_file = NULL;
	char *prob_mat_file = NULL;
	char *data_file = NULL;
	int img_row = 0, img_col = 0;

	for (int i = 0; i < (argc); i++) {
		if (strcmp(argv[i], "-d") == 0) {
			if ((i+1)<argc){img_row = atoi(argv[i + 1]);}
			if ((i+2)<argc){img_col = atoi(argv[i+2]);}
		} else if (strcmp(argv[i], "-m") == 0) {
			if ((i+1)<argc){metric_file = argv[i + 1];}
		} else if (strcmp(argv[i], "-e") == 0) {
			if ((i+1)<argc){prob_mat_file = argv[i + 1];}
		} else if (strcmp(argv[i],"-i")==0){
			if ((i+1)<argc){data_file = argv[i + 1];}
		}
	}
	if (metric_file && prob_mat_file && data_file) {
		int row_metric = 0,col_metric = 0,row_pmat = 0,col_pmat = 0,row_data = 0,col_data = 0;
		const char *str = NULL;
		const char *substr1[] = {"Mean","mean","MEAN", "Median","median","MEDIAN","Mode","mode","MODE"};
		checkDim_file(metric_file, &row_metric, &col_metric); /* checkDim_file defined in <data_IO.h>. */
		checkDim_file(prob_mat_file, &row_pmat, &col_pmat);
		checkDim_file(data_file, &row_data, &col_data);
		printf("Dimensions of Input Metric Results File: Rows = %d, Columns = %d\n",row_metric,col_metric);
		printf("Dimensions of Input Probability Matrix Results File: Rows = %d, Columns = %d\n",row_pmat,col_pmat);
		printf("Dimensions of Input Data File File: Rows = %d, Columns = %d\n",row_data,col_data);
		if (col_metric != P){
			fprintf(stderr, "Wrong Metric Results_File <%s> argument provided.\n",metric_file);
			return EXIT_FAILURE;
		} else if (row_pmat != row_data || col_pmat != row_metric){
			fprintf(stderr, "Either wrong Probability Matrix Results_File <%s> OR Wrong Data File <%s> argument provided.\n",prob_mat_file,data_file);
			return EXIT_FAILURE;
		} else if ((img_row*img_col)!=row_data){
			fprintf(stderr, "Either wrong Image Row/Height or Column/Width Values entered OR Wrong Data File <%s> argument provided.\n",data_file);
			return EXIT_FAILURE;
		}         
		else {
			for (int i = 0;i<(int)(sizeof(substr1)/sizeof(substr1[0]));i++){
				if (strstr(metric_file,substr1[i])){
					str = substr1[i];
					//strcpy(str,substr1[i]);
				}
			}
			if (str==NULL){
				fprintf(stderr, "Wrong Metric Results_File <%s> argument provided.\n",metric_file);      
				return EXIT_FAILURE;                                                              
			}

			int *ind;
			//ind = create_1D_int_array(&row_pmat);
			MAKE_VECTOR(ind,row_pmat);
			init_1D_int_array(ind, &row_pmat);
			//print_int_Vector(ind,&(int){100});

			double **pmat, **metric;
			//pmat = create_2D_array(&row_pmat, &col_pmat);
			MAKE_MATRIX(pmat,row_pmat,col_pmat);
			init_2D_array(pmat,&row_pmat, &col_pmat);
			createMatrix_file(prob_mat_file, pmat, &row_pmat, &col_pmat);
			//printMatrix(pmat,&row_pmat,10,&col_pmat,0);

			//metric = create_2D_array(&row_metric, &col_metric);
			MAKE_MATRIX(metric,row_metric,col_metric);
			init_2D_array(metric,&row_metric, &col_metric);
			createMatrix_file(metric_file, metric, &row_metric, &col_metric);
			//printMatrix(metric,&row_metric,10,&col_metric,0);

			int **clust;
			//clust = create_2D_int_array(&img_row, &img_col);
			MAKE_MATRIX(clust,img_row,img_col);
			init_2D_int_array(clust,&img_row, &img_col);
			//print_int_Matrix(clust, &img_row,10, &img_col, 0);

			identify_cluster(ind, pmat, &row_pmat, &col_pmat);
			//print_int_Vector(ind,&(int){10});

			cluster_matrix(clust, &img_row, &img_col, ind, &row_pmat);
			//print_int_Matrix(clust, &img_row,1, &img_col, 0);
			//printf("\n");
			//print_int_Matrix(clust, &img_row,1, &img_col, 1);

			double **metric_red, **metric_green, **metric_blue;
			//metric_red = create_2D_array(&img_row, &img_col);
			MAKE_MATRIX(metric_red,img_row,img_col);	
			init_2D_array(metric_red,&img_row, &img_col);
			//metric_green = create_2D_array(&img_row, &img_col);
			MAKE_MATRIX(metric_green,img_row,img_col);
			init_2D_array(metric_green,&img_row, &img_col);
			//metric_blue = create_2D_array(&img_row, &img_col);
			MAKE_MATRIX(metric_blue,img_row,img_col);
			init_2D_array(metric_blue,&img_row, &img_col);

			double *ind_m;
			//ind_m = create_1D_array(&row_pmat);
			MAKE_VECTOR(ind_m,row_pmat);
			init_1D_array(ind_m, &row_pmat);
			identify_metric_cluster(ind_m, pmat, &row_pmat, &col_pmat, metric, 1);
			cluster_metric_matrix(metric_red, &img_row, &img_col, ind_m, &row_pmat);
			init_1D_array(ind_m, &row_pmat);
			identify_metric_cluster(ind_m, pmat, &row_pmat, &col_pmat, metric, 2);
			cluster_metric_matrix(metric_green, &img_row, &img_col, ind_m, &row_pmat);
			init_1D_array(ind_m, &row_pmat);
			identify_metric_cluster(ind_m, pmat, &row_pmat, &col_pmat, metric, 3);
			cluster_metric_matrix(metric_blue, &img_row, &img_col, ind_m, &row_pmat);

			printf("Red\n");
			printMatrix(metric_red,&img_row,1,&img_col,0); // Print out 1 Row of Red pixel values across image dimensions.
			printf("Green\n");
			printMatrix(metric_green,&img_row,1,&img_col,0); // Print out 1 Row of Green pixel values across image dimensions.
			printf("Blue\n");
			printMatrix(metric_blue,&img_row,1,&img_col,0); // Print out 1 Row of Blue pixel values across image dimensions.

			//save_file_2D_data("Cluster_Indicator.out", (void **)clust, &img_row, &img_col, 'i');
			//save_file_int_2D_data("Cluster_Indicator.out", clust, &img_row, &img_col);

			char result[MAX_LINE_LENGTH];
			
			//strcpy(result,"Cluster_");
			//strcat(result,str);
			//save_file_2D_data("Cluster_Means_Indicator_Red.out", (void **)metric_red, &img_row, &img_col, 'd');
			//save_file_2D_data(strcat(result,"_Indicator_Red.out"), (void **)metric_red, &img_row, &img_col, 'd');
			//save_file_dbl_2D_data(strcat(result,"_Indicator_Red.out"), metric_red, &img_row, &img_col);
			
			/*strcpy(result,"");			
			if (strstr(metric_file,"_Metric")){ 
			update_filename(metric_file,"_Metric","Cluster_Indicator_Red.out",result);
			} else {
				update_filename(metric_file,".out","Cluster_Indicator_Red.out",result);
			}
			save_file_dbl_2D_data(result, metric_red, &img_row, &img_col);*/
			
			
			//strcpy(result,"Cluster_");
			//strcat(result,str);
			
			/*strcpy(result,"");
			if (strstr(metric_file,"_Metric")){ 
			update_filename(metric_file,"_Metric","Cluster_Indicator_Green.out",result);
			} else {
				update_filename(metric_file,".out","Cluster_Indicator_Green.out",result);
			}
			save_file_dbl_2D_data(result, metric_green, &img_row, &img_col);*/
			
			//save_file_dbl_2D_data(strcat(result,"_Indicator_Green.out"), metric_green, &img_row, &img_col);
			//save_file_2D_data(strcat(result,"_Indicator_Green.out"), (void **)metric_green, &img_row, &img_col, 'd');
			//save_file_2D_data("Cluster_Means_Indicator_Green.out", (void **)metric_green, &img_row, &img_col, 'd');
			//strcpy(result,"Cluster_");
			//strcat(result,str);
			
			/*strcpy(result,"");
			if (strstr(metric_file,"_Metric")){ 
			update_filename(metric_file,"_Metric","Cluster_Indicator_Blue.out",result);
			} else {
				update_filename(metric_file,".out","Cluster_Indicator_Blue.out",result);
			}
			save_file_dbl_2D_data(result, metric_blue, &img_row, &img_col);*/
			
			//save_file_dbl_2D_data(strcat(result,"_Indicator_Blue.out"), metric_blue, &img_row, &img_col);
			//save_file_2D_data(strcat(result,"_Indicator_Blue.out"), (void **)metric_blue, &img_row, &img_col, 'd');
			//save_file_2D_data("Cluster_Means_Indicator_Blue.out", (void **)metric_blue, &img_row, &img_col, 'd');

			strcpy(result,"");
			if (strstr(metric_file,"_Metric")){ 
			update_filename(metric_file,"_Metric","color_quantized_image.png",result);
			} else {
				update_filename(metric_file,".out","color_quantized_image.png",result);
			}
			write_png_file(metric_red, metric_green, metric_blue, row_data, col_data, img_row, img_col, result);

			//int npar = 9;
			//double **clust_means_EM = create_2D_array(&row_metric,&col_metric), **data = create_2D_array(&row_data,&col_data), **par = create_2D_array(&row_metric,&npar);
			//createMatrix_file(data_file,data,&row_data,&col_data);
			//createMatrix_file("data_RGB_snedecorMural_EM_Pars_result.out", par, &row_metric, &npar);
			//cluster_means_EM(data, row_data, col_data, par, row_metric, pmat, clust_means_EM);

			//strcpy(result,"");
			//update_filename(metric_file,"_Metric","Cluster_Indicator_Means.out",result);
			//save_file_dbl_2D_data(result, clust_means_EM, &row_metric, &col_metric);

			//strcpy(result,"");			
			//update_filename(metric_file,"_Metric","cluster_indicator_quantized_image.png",result);
			//write_clust_ind_png_file(clust, row_data, col_data, img_row, img_col, result, clust_means_EM);

			//Free Memory
			
			
			//substr1=NULL;
			//free_2D_array(par,&row_metric);
			//free_2D_array(data,&row_data);
			//free_2D_array(clust_means_EM,&row_metric);
			
			//free_2D_array(metric_red,&img_row);
			FREE_MATRIX(metric_red);
			//free_2D_array(metric_green,&img_row);
			FREE_MATRIX(metric_green);
			//free_2D_array(metric_blue,&img_row);
			FREE_MATRIX(metric_blue);
			//free_1D_array(ind_m);
			FREE_VECTOR(ind_m);
			//free_2D_array(metric,&row_metric);
			FREE_MATRIX(metric);
			//free_2D_array(pmat,&row_pmat);
			FREE_MATRIX(pmat);
			//free_1D_int_array(ind);
			FREE_VECTOR(ind);
			//free_2D_int_array(clust, &img_row);
			FREE_MATRIX(clust);
			
			metric_file=NULL;
			prob_mat_file=NULL;
			data_file=NULL;
			str=NULL;
		}

	} else {
		fprintf(stderr, "Invalid arguments provided.\n");
		return EXIT_FAILURE;
	}

	clock_t end = clock();
	printf("\n Total execution time for the Program for \"Creation of Quantized Image in PNG format based on Metrics obtained from results of EM algorithm\" in seconds = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);
	return EXIT_SUCCESS;
}
