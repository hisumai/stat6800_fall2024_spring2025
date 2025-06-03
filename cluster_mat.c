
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


int main(int argc, char *argv[]){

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
        checkDim_file(metric_file, &row_metric, &col_metric);
        checkDim_file(prob_mat_file, &row_pmat, &col_pmat);
        checkDim_file(data_file, &row_data, &col_data);
        printf("Dimensions of Input Metric Results File: Rows = %d, Columns = %d\n",row_metric,col_metric);
        printf("Dimensions of Input Probability Matrix Results File: Rows = %d, Columns = %d\n",row_pmat,col_pmat);
        printf("Dimensions of Input Data File File: Rows = %d, Columns = %d\n",row_data,col_data);
        if (row_metric != G || col_metric != P){
            fprintf(stderr, "Wrong Metric Results_File <%s> argument provided.\n",metric_file);
            return EXIT_FAILURE;
        } else if (row_pmat != row_data || col_pmat != G){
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
            ind = create_1D_int_array(&row_pmat);
            init_1D_int_array(ind, &row_pmat);
            print_int_Vector(ind,&(int){100});

            double **pmat, **metric;
            pmat = create_2D_array(&row_pmat, &col_pmat);
            init_2D_array(pmat,&row_pmat, &col_pmat);
            createMatrix_file(prob_mat_file, pmat, &row_pmat, &col_pmat);
            printMatrix(pmat,&row_pmat,10,&col_pmat,0);

            metric = create_2D_array(&row_metric, &col_metric);
            init_2D_array(metric,&row_metric, &col_metric);
            createMatrix_file(metric_file, metric, &row_metric, &col_metric);
            printMatrix(metric,&row_metric,10,&col_metric,0);

            int **clust;
            clust = create_2D_int_array(&img_row, &img_col);
            init_2D_int_array(clust,&img_row, &img_col);
            print_int_Matrix(clust, &img_row,10, &img_col, 0);

            identify_cluster(ind, pmat, &row_pmat, &col_pmat);
            print_int_Vector(ind,&(int){100});

            cluster_matrix(clust, &img_row, &img_col, ind, &row_pmat);
            print_int_Matrix(clust, &img_row,10, &img_col, 0);
            printf("\n");
            print_int_Matrix(clust, &img_row,10, &img_col, 1);

            double **metric_red, **metric_green, **metric_blue;
            metric_red = create_2D_array(&img_row, &img_col);                     
            init_2D_array(metric_red,&img_row, &img_col);
            metric_green = create_2D_array(&img_row, &img_col);
            init_2D_array(metric_green,&img_row, &img_col);
            metric_blue = create_2D_array(&img_row, &img_col);
            init_2D_array(metric_blue,&img_row, &img_col);

            double *ind_m;
            ind_m = create_1D_array(&row_pmat);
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
            printMatrix(metric_red,&img_row,10,&img_col,0);
            printf("Green\n");
            printMatrix(metric_green,&img_row,10,&img_col,0);
            printf("Blue\n");
            printMatrix(metric_blue,&img_row,10,&img_col,0);

            //save_file_2D_data("Cluster_Indicator.out", (void **)clust, &img_row, &img_col, 'i');
            save_file_int_2D_data("Cluster_Indicator.out", clust, &img_row, &img_col);

            char result[MAX_LINE_LENGTH];
            strcpy(result,"Cluster_");
            strcat(result,str);


            //save_file_2D_data("Cluster_Means_Indicator_Red.out", (void **)metric_red, &img_row, &img_col, 'd');
            //save_file_2D_data(strcat(result,"_Indicator_Red.out"), (void **)metric_red, &img_row, &img_col, 'd');
            save_file_dbl_2D_data(strcat(result,"_Indicator_Red.out"), metric_red, &img_row, &img_col);
            strcpy(result,"NULL");
            strcpy(result,"Cluster_");
            strcat(result,str);
            save_file_dbl_2D_data(strcat(result,"_Indicator_Green.out"), metric_green, &img_row, &img_col);
            //save_file_2D_data(strcat(result,"_Indicator_Green.out"), (void **)metric_green, &img_row, &img_col, 'd');
            //save_file_2D_data("Cluster_Means_Indicator_Green.out", (void **)metric_green, &img_row, &img_col, 'd');
            strcpy(result,"NULL");
            strcpy(result,"Cluster_");
            strcat(result,str);
            save_file_dbl_2D_data(strcat(result,"_Indicator_Blue.out"), metric_blue, &img_row, &img_col);
            //save_file_2D_data(strcat(result,"_Indicator_Blue.out"), (void **)metric_blue, &img_row, &img_col, 'd');
            //save_file_2D_data("Cluster_Means_Indicator_Blue.out", (void **)metric_blue, &img_row, &img_col, 'd');


            //Free Memory
            str=NULL;
            //substr1=NULL;
            free_2D_array(metric_red,&img_row);
            free_2D_array(metric_green,&img_row);
            free_2D_array(metric_blue,&img_row);
            free_1D_array(ind_m);
            free_2D_array(metric,&row_metric);
            free_2D_array(pmat,&row_pmat);
            free_1D_int_array(ind);
            free_2D_int_array(clust, &img_row);
            metric_file=NULL;
            prob_mat_file=NULL;
            data_file=NULL;
        }

    } else {
        fprintf(stderr, "Invalid arguments provided.\n");
        return EXIT_FAILURE;
    }


    return EXIT_SUCCESS;
}
