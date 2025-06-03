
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
#include "data_IO.h"

void compute_mean(double **arr, double **res, int *r, int *c);

void compute_median(double **arr, double **res, int *r, int *c);

void compute_mode(double **arr, double **res, int *r, int *c);






void compute_mean(double **arr, double **res, int *r, int *c){

    for (int i = 0;i<(*r);i++){
        for (int j = 0 ;j<(*c);j++){
            res[i][j] = (arr[i][3+j]*tgamma(1 + (1/arr[i][j]))*tgamma(arr[i][3+j]))/(tgamma(1 + (1/arr[i][j])+arr[i][3+j]));
            res[i][j] = gsl_cdf_gaussian_P(res[i][j], 1.0);
            res[i][j] = (res[i][j]*257-1)/255;
        }
    }
    return;
} 

void compute_median(double **arr, double **res, int *r, int *c){

    for (int i = 0;i<(*r);i++){
        for (int j = 0;j<(*c);j++){
            res[i][j] = pow(1 - pow(2.0,(-1)*(1/arr[i][3+j])),1/arr[i][j]);
            res[i][j] = gsl_cdf_gaussian_P(res[i][j], 1.0);
            res[i][j] = (res[i][j]*257-1)/255;
        }
    }

    return;
}

void compute_mode(double **arr, double **res, int *r, int *c){

    for (int i = 0;i<(*r);i++){
        for (int j = 0;j<(*c);j++){
            if ((arr[i][j]>1.0 && arr[i][3+j]>1.0) || (arr[i][j]==1.0 && arr[i][3+j]>1.0) || (arr[i][j]>1.0 && arr[i][3+j]==1.0)){
                res[i][j] = pow((arr[i][j]-1)/(arr[i][j]*arr[i][3+j]-1),1/arr[i][j]);
                res[i][j] = gsl_cdf_gaussian_P(res[i][j], 1.0);
                res[i][j] = (res[i][j]*257-1)/255;
            }
        }
    }
    return;
}

int main(int argc, char*argv[]){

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

        int r = 0, c = 0, n_marg = N_MARGINAL, n_p = P;
        checkDim_file(file_path, &r, &c);
        printf("Dimensions of Input File: Rows = %d, Columns = %d\n",r,c);
        if (r != G || c != NPAM){
            fprintf(stderr, "Wrong Estimated_Parameters_File arguments provided.\n");
            return EXIT_FAILURE;
        } else {
            double **arr;
            arr = create_2D_array(&r, &n_marg);
            init_2D_array(arr,&r,&n_marg);
            //printMatrix(arr,&r,r,&n_marg,0);
            //fill_2D_array(arr,&r,&n_marg,5);
            //printMatrix(arr,&r,r,&n_marg,0);
            //printMatrix(arr,&r,r,&n_marg,0);
            createMatrix_file(file_path, arr, &r, &n_marg);
            printMatrix(arr,&r,r,&n_marg,0);

            // Create Arrays for Computing Mean, Median, Mode
            double **means, **median, **mode;
            means = create_2D_array(&r, &n_p);
            init_2D_array(means,&r,&n_p);
            median = create_2D_array(&r, &n_p);
            init_2D_array(median,&r,&n_p);
            mode = create_2D_array(&r, &n_p);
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
            update_filename(file_path,"_Pars_Values","Means_Metric.out",str1);
            update_filename(file_path,"_Pars_Values","Median_Metric.out",str2);
            update_filename(file_path,"_Pars_Values","Mode_Metric.out",str3);


            //save_file_2D_data("EM_Means_Metric.out", (void **)means, &r, &n_p, 'd');
            //save_file_2D_data(str1, (void **)means, &r, &n_p, 'd');
            save_file_dbl_2D_data(str1, means, &r, &n_p);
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
            free_2D_array(mode,&r);
            free_2D_array(median,&r);
            free_2D_array(means,&r);
            free_2D_array(arr,&r);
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

    return EXIT_SUCCESS;
}
