
// Code to produce Color-quantized image using K-means Cluster Assignment and using the Metrics value obtained for from K-means clustering.


/*

   To compile:

   gcc -c data_IO.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

   gcc -o kmeans_cluster_mat kmeans_cluster_mat.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -lpng -O3

// For Debubbing gnu or valgrind
gcc -o kmeans_cluster_mat kmeans_cluster_mat.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -lpng -g

// To use valgrind
valgrind --tool=memcheck --leak-check=yes --show-reachable=yes --num-callers=20  --track-fds=yes --track-origins=yes -v ./kmeans_cluster_mat -d <Row (or,Height)> <Col (or,Width)> -m <Metrics_Output_File_Name Path> -k <K-Means_Cluster_file>

// For -fsanitize=address flag
gcc -o kmeans_cluster_mat kmeans_cluster_mat.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -lpng -g -fsanitize=address -fno-omit-frame-pointer

To execute: ./kmeans_cluster_mat -d <Row (or,Height)> <Col (or,Width)> -m <Metrics_Output_File_Name Path> -k <K-Means_Cluster_file>

*/

#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include <png.h>
//#include "array_sep25.h" /* Shared from Prof. Maitra's MLE C code on Sep 09, 2025. */
#include "kmeans_MLE_v1.h" /* Functions used by source file <kmeans_MLE_v1.c>. */

double max_ind(double *arr, int *size);
void identify_cluster(int *ind, double **pmat, int *p_row, int *p_col);
void cluster_matrix(int **clu, int *clu_r, int *clu_c, int *ind, int *size);
void identify_metric_cluster(double *ind, double **pmat, int *p_row, int *p_col, double **metric, int rgb);
void cluster_metric_matrix(double **clu, int *clu_r, int *clu_c, double *ind, int *size);



double max_ind(double *arr, int *size){
	double max=arr[0]; //-1.0
	for (int i = 1;i<(*size);i++){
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

int get_pixel_value(double val,int oldMin,int oldMax,int newMin,int newMax){
	return ((((val-oldMin)*(newMax-newMin))/(oldMax-oldMin)) + newMin);
}

// Function to change from scale (0,1) to (0,255), based on code in <codes/mainPNGcq1.c> file shared by Prof. Maitra <Sep'25>
int get_pixel_value_new(double val){
	return MIN(round(257*val)-1,255);
}


// This function is used to print to a PNG file of image dimensions, either metrics assigned to kmeans cluster indicators, OR, kmeans clustering means assigned to kmeans cluster indicators.
//void write_png_file(double **arr, int **ar, int *ind,int r, int c, int img_row, int img_col, char *file){
void write_png_img_file(double **arr, int r, int c, int img_row, int img_col, char *file){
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

		if (arr){
			for (int i = 0;i<img_col;i++){
				for (int j = 0;j<img_row;j++){
					for (int k = 0;k<c;k++){
						//row_pointers[i][j*3+k] = (png_byte)arr[img_row*i + j][k];
						//row_pointers[j][i*3+k] = (png_byte)get_pixel_value(arr[img_row*i + j][k],0,1,0,255);
						//row_pointers[j][i*c+k] = (png_byte)get_pixel_value(arr[img_row*i + j][k],0,1,0,255);
						row_pointers[j][i*c+k] = (png_byte)get_pixel_value_new(arr[img_row*i + j][k]);
						//printf("row_pointers[%d][%d] = %d\n",j,i*c+k,get_pixel_value(arr[img_row*i + j][k],0,1,0,255));
					}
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

		printf("Successfully created %dx%d PNG image file <%s>\n", img_col, img_row,file);

		return;
	}
}

// This function not required currently; This was to convert matrix of integer cluster indicators to png file.
void write_int_png_file(int **arr, int r, int c, int img_row, int img_col, char *file){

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
					row_pointers[j][i*c+k] = (png_byte)get_pixel_value((double) arr[img_row*i + j][k],0,15,0,255); 			
					printf("row_pointers[%d][%d] = %d\n",j,i*c+k,arr[img_row*i + j][k]);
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

		printf("Successfully created %dx%d PNG image file <%s>\n", img_col, img_row,file);



		return;
	}
}

int main(int argc, char *argv[]){
	clock_t begin = clock();
	if (argc != 8) {
		fprintf(stderr, "Usage: %s -d <Row (or,Height)> <Col (or,Width)> -m <Metrics_Output_File_Name Path> -k <K-Means_Cluster_file>\n", argv[0]);
		return EXIT_FAILURE;
	}

	char *metric_file = NULL;
	char *kmeans_file = NULL;
	//char *data_file = NULL;
	int img_row = 0, img_col = 0;

	for (int i = 0; i < (argc); i++) {
		if (strcmp(argv[i], "-d") == 0) {
			if ((i+1)<argc){img_row = atoi(argv[i + 1]);}
			if ((i+2)<argc){img_col = atoi(argv[i+2]);}
		} else if (strcmp(argv[i], "-m") == 0) {
			if ((i+1)<argc){metric_file = argv[i + 1];}
		} else if (strcmp(argv[i], "-k") == 0) {
			if ((i+1)<argc){kmeans_file = argv[i + 1];}
		} 
		//else if (strcmp(argv[i],"-i")==0){
		//   if ((i+1)<argc){data_file = argv[i + 1];}
		// }
	}
	//if (metric_file && kmeans_file && data_file) {
	if (metric_file && kmeans_file) {
		int row_metric = 0,col_metric = 0,row_kmeans = 0,col_kmeans = 0;
		const char *str = NULL;
		const char *substr1[] = {"Mean","mean","MEAN", "Median","median","MEDIAN","Mode","mode","MODE"};
		checkDim_file(metric_file, &row_metric, &col_metric);
		checkDim_file(kmeans_file, &row_kmeans, &col_kmeans);
		//checkDim_file(data_file, &row_data, &col_data);
		printf("Dimensions of Input Metric Results File: Rows = %d, Columns = %d\n",row_metric,col_metric);
		printf("Dimensions of Input Kmeans Cluster File: Rows = %d, Columns = %d\n",row_kmeans,col_kmeans);

		//printf("Dimensions of Input Data File File: Rows = %d, Columns = %d\n",row_data,col_data);
		// G = 16 defined in <constants.h>; Previously, row_metric != G

		if (row_metric != count_groups_file(kmeans_file) || col_metric != P){
			fprintf(stderr, "Wrong Metric Results_File <%s> argument provided.\n",metric_file);
			return EXIT_FAILURE;
		} else if (row_kmeans != (img_row*img_col) || col_kmeans!=1){
			fprintf(stderr, "Either wrong K-means Cluster assignment_File <%s> OR Wrong Image Row/Height <%d> or Column/Width Values <%d> entered as arguments.\n",kmeans_file,img_row,img_col);
			return EXIT_FAILURE;
		}
		
		//else if ((img_row*img_col)!=row_data){
		//    fprintf(stderr, "Either wrong Image Row/Height or Column/Width Values entered OR Wrong Data File <%s> argument provided.\n",data_file);
		//    return EXIT_FAILURE;
		//}         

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
			//ind = create_1D_int_array(&row_kmeans);
			MAKE_VECTOR(ind,row_kmeans);
			FILE *fp = fopen(kmeans_file,"r");
			if (fp==NULL) {
				fprintf(stderr, "Error opening file: %s\n", kmeans_file);
				return EXIT_FAILURE;
			}
			char line[MAX_LINE_LENGTH];
			int line_count = 0;
			int b = 0,num;
			while (fgets(line, sizeof(line), fp)) {
				b = sscanf(line,"%d",&num);
				if (b>0){
					ind[line_count] = num;
					line_count++;}
				if (line_count>=row_kmeans){
					break;
				}		 
			}
			fclose(fp);

			printf("First few observations of the cluster assignment vector\n");
			print_int_Vector(ind,&(int){100});

			double **metric; //=create_2D_array(&row_metric, &col_metric);
			MAKE_MATRIX(metric,row_metric,col_metric);
			createMatrix_file(metric_file, metric, &row_metric, &col_metric);
			printMatrix(metric,&row_metric,row_metric,&col_metric,0);

			double **kmeans_data; //= create_2D_array(&row_kmeans, &col_metric); //, **metric=create_2D_array(&row_metric, &col_metric);
			MAKE_MATRIX(kmeans_data,row_kmeans,col_metric);
			//metric = create_2D_array(&row_metric, &col_metric);
			//init_2D_array(metric,&row_metric, &col_metric);
			//createMatrix_file(metric_file, metric, &row_metric, &col_metric);
			//printMatrix(metric,&row_metric,row_metric,&col_metric,0);

			//kmeans_data = create_2D_array(&row_kmeans, &col_metric);

			// Copying the metric kth component vector to kth position of k-means-data-array
			for (int i = 0;i<row_kmeans;i++){
				//   kmeans_data[i] = metric[ind[i]];
				memcpy(kmeans_data[i],metric[ind[i]],(size_t)col_metric*sizeof(double));
			}
			//init_2D_array(kmeans_data,&row_kmeans, &col_metric);
			printf("First few rows of K-means-cluster-based Metrics-assigned data\n");
			printMatrix(kmeans_data,&row_kmeans,10,&col_metric,0);
			printf("Last few rows of K-means-cluster-based Metrics-assigned data\n");
			printMatrix(kmeans_data,&row_kmeans,10,&col_metric,1);

			char str1[100];
			//  data_RGB_snedecorMural_Kmeans_Means_Metric.out
			// data_RGB_snedecorMural_cluster.out
			
			if (strstr(metric_file,"Metric")){
				
				//update_filename(metric_file,"_Metric","quantized.out",str1);
				//save_file_dbl_2D_data(str1, kmeans_data, &row_kmeans, &col_metric);  
				//printf("Kmeans-clustering-assigned-Metric-based Color-Quantized data saved to file <%s>\n",str1);
				strcpy(str1,"");
				update_filename(metric_file,"_Metric","color_quantized_image.png",str1);
				write_png_img_file(kmeans_data, row_kmeans, col_metric, img_row, img_col, str1);
				//printf("Kmeans-clustering-assigned-Metric-based Color-Quantized image saved to file <%s>\n",str1);

			} else if (strstr(metric_file,"_cluster_means.out")){
				//update_filename(metric_file,"_cluster_means.out","cluster_indicator_quantized.out",str1);
				//save_file_dbl_2D_data(str1, kmeans_data, &row_kmeans, &col_metric);  
				//printf("Kmeans-cluster-indicators-based Color-Quantized data saved to file <%s>\n",str1);
				strcpy(str1,"");
				update_filename(metric_file,"_cluster_means.out","cluster_indicator_color_quantized_image.png",str1);
				write_png_img_file(kmeans_data, row_kmeans, col_metric, img_row, img_col, str1);
			} else {
				fprintf(stderr, "Wrong Metric Results_File <%s> argument provided.\n",metric_file);      
				return EXIT_FAILURE;
			}



			// _K-cluster_means ; data_RGB_snedecorMural_K-cluster_means.out (means from K-means clustering)
			//int **clust_ind_tri = create_2D_int_array(&row_kmeans, &col_metric); 
			//,**clust_ind = create_2D_int_array(&row_kmeans, &col_kmeans);
			//for (int i = 0;i<row_kmeans;i++){
			// clust_ind[i][0] = ind[i];
			//	for (int j = 0;j<col_metric;j++){
			//   clust_ind_tri[i][j] = ind[i];
			// }
			// }
			//strcpy(str1,"");
			//update_filename(kmeans_file,".out","indicator_trivariate_color_quantized_image.png",str1);
			//write_int_png_file(clust_ind_tri, row_kmeans, col_metric, img_row, img_col, str1);
			//strcpy(str1,"");
			//update_filename(kmeans_file,".out","indicator_color_quantized_image.png",str1);
			//write_int_png_file(clust_ind, row_kmeans, col_kmeans, img_row, img_col, str1);
			//printf("Cluster_Ind_trivariate\n");
			//print_int_Matrix(clust_ind_tri,&row_kmeans,50,&col_metric,0);
			//printf("\n");
			//print_int_Matrix(clust_ind_tri,&row_kmeans,50,&col_metric,1);
			//printf("Cluster_Ind_Matrix\n");
			//print_int_Matrix(clust_ind,&row_kmeans,50,&col_kmeans,0);
			//printf("\n");
			//print_int_Matrix(clust_ind,&row_kmeans,50,&col_kmeans,1);

			//Free Memory
			str=NULL;
			
			//substr1=NULL;
			//free_2D_int_array(clust_ind,&row_kmeans);
			//free_2D_int_array(clust_ind_tri,&row_kmeans);			
			
			//for (int i = 0;i<row_kmeans;i++){
			//	free(kmeans_data[i]);
			//	kmeans_data[i]=NULL;
			//}
			//free(kmeans_data);
			//kmeans_data=NULL;
			
			FREE_MATRIX(kmeans_data);

			//for (int i = 0;i<row_metric;i++){
			//	free(metric[i]);
			//	metric[i]=NULL;
			//}
			//free(metric);			
			//metric=NULL;
			
			FREE_MATRIX(metric);

			//free_2D_array(kmeans_data,&row_kmeans);
			//free_2D_array(metric,&row_metric);
			//free_2D_array(kmeans_data,&row_kmeans);
			//free_1D_int_array(ind);
			
			FREE_VECTOR(ind);
			
			metric_file=NULL;
			kmeans_file=NULL;
		}

	} else {
		fprintf(stderr, "Invalid arguments provided.\n");
		return EXIT_FAILURE;
	}

	clock_t end = clock();
	printf("\n \"K-means MLE based Quantized Image Creation\" Program's total Execution Time in seconds = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);
	return EXIT_SUCCESS;
}
