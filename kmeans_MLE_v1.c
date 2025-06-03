
/*

   To compile:

   gcc -c data_IO.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

   gcc -c compute.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

//gcc -c optimize.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

gcc -c nelder_mead_min_v0.c -Wall -Wextra -pedantic -std=c17 -lm -O3
OR
gcc -c nelder_mead_min.c -Wall -Wextra -pedantic -std=c17 -lm -O3

gcc -o MLE_new.o -c MLE_new_v1.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

gcc -o marginal.o -c marginal_v1.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

// To create executable 
gcc -o kmeans_MLE_v1 kmeans_MLE_v1.c data_IO.o compute.o nelder_mead_min.o MLE_new.o marginal.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
OR
gcc -o kmeans_MLE_v1 kmeans_MLE_v1.c data_IO.o compute.o nelder_mead_min_v0.o MLE_new.o marginal.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3

// For Memory Leaks Compilation (For gdb or valgrind)
gcc -o kmeans_MLE_v1 kmeans_MLE_v1.c data_IO.o compute.o nelder_mead_min_v0.o MLE_new.o marginal.o -Wall -Wextra -pedantic -std=c    17 -lm -lgsl -lgslcblas -g

// // For Memory Leaks Compilation (For gcc flag -fsanitize=address)
gcc -o kmeans_MLE_v1 kmeans_MLE_v1.c data_IO.o compute.o nelder_mead_min_v0.o MLE_new.o marginal.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -fsanitize=address -fno-omit-frame-pointer




//gcc -c nelder_mead_min_v2.c -Wall -Wextra -pedantic -std=c17 -lm -O3 -g

//gcc -c nelder_mead_min_v3.c -Wall -Wextra -pedantic -std=c17 -lm -O3 -g


//gcc -o kmeans_MLE kmeans_MLE.c data_IO.o compute.o optimize.o nelder_mead_min_v2.o nelder_mead_min_v3.o nelder_mead_min_v1.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -O3

// For Memory Leaks.
//gcc -o kmeans_MLE kmeans_MLE.c data_IO.o compute.o optimize.o nelder_mead_min_v2.o nelder_mead_min_v3.o nelder_mead_min_v1.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -O3 -fsanitize=address

OR

//gcc -o kmeans_MLE kmeans_MLE.c data_IO.o compute.o optimize.o nelder_mead_min_v2.o nelder_mead_min_v3.o nelder_mead_min_v1.o -Wall -Wextra -peda    ntic -std=c17 -lm -lgsl -lgslcblas -g -O3 -fsanitize=address -fno-omit-frame-pointer



To execute:

./kmeans_MLE -d <Data File> -k <k-means Clustering Output File>

Ex: ./kmeans_MLE -d data_RGB_snedecorMural.txt -k kmeans_cluster_snedecorMural.out

*/

#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include "compute.h"
#include "optimize.h"
#include "marginal.h"
#include "MLE_new_v1.h"


/*

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_cdf.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_cblas.h>
#include <gsl/gsl_multimin.h>
#include"nelder_mead_min_v2.h"
#include <unistd.h>
#define MAX_LINE_LENGTH 1024
#define G 16 // Number of components
#define MAXITER 100 // Number of Maximum Iterations for the algorithm.
#define NPAM 9 // Number of Parameters

static inline void checkDim(const char *file_path, int *r, int *c);
static inline void createMatrix(const char *file_path,double **arr);
static inline void printMatrix(double **arr, int *nrow,int r, int *c, int tail);
static inline void printVector(double *arr,int *size);



void checkDim(const char *file_path, int *r, int *c){

FILE *fp1;
fp1 = fopen(file_path,"r");
if (fp1==NULL) {
fprintf(stderr, "Error opening .txt file: %s\n", file_path);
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

 void createMatrix(const char *file_path,double **arr){
 FILE *fp1;
 fp1 = fopen(file_path,"r");
 if (fp1==NULL) {
 fprintf(stderr, "Error opening .txt file: %s\n", file_path);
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



void printVector(double *arr,int *size){
    for (int i = 0;i<(*size);i++){
        printf("%f ",arr[i]);
    }
    printf("\n");
    return;
}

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

// *********** Function Declarations *********************

//void update_filename(char *original, char *exclude, char *suffix, char *result);

int sum_int_Vector(int *arr, int *size);

void find_kmeans_comp_size(char *str, int *arr, int n);

void extract_kmeans_partition(char *str2, double **data, double **data_partition, int *r_data, int *c_data, int *n_ind, int cnt_ind);

void find_MLE_kmeans_group(char *str2, double **data, double **data_partition, int *r_data, int *c_data, int *index, int *n_index, double **par,     int *n_mar, int *n_cop, char *str, int *col_par);

void extract_init_pars_value_file(char *str,double **par,int *n_index,int *col_par);

//void save_file_dbl_2D_data(const char *str, double **arr, int *r, int *c);

// *************** End of Function Declarations **************


// ************** Function Definitions *******************************

/*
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
// *ar=NULL;
//free_dbl_ptr_var(ar);	

fclose(fp);
return;
}
*/
/*
   void update_filename(char *original, char *exclude, char *suffix, char *result){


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
printf("Resulting string: %s\n", result);
// Free the allocated memory
//free(extracted);
//extracted = NULL;
} else {
// If exclude is not found, just copy the original filename and append the suffix
strcpy(result, original);
strcat(result, "_");
strcat(result, suffix);
}
return;
}*/

void find_kmeans_comp_size(char *str, int *arr, int n){
    char file_out_1[MAX_LINE_LENGTH];
    update_filename(str,"_cluster","Kmeans_cluster_freq_C.out",file_out_1);

    //strcpy(file_in_1,str);
    //token = strtok(file_in_1,"_cluster");
    //printf("token = %s\n",token);
    //if (token){
    //    strcpy(file_out_1,token);
    //}
    //strcat(file_out_1, "_Kmeans_cluster_freq_C.out");
    //printf("%s\n",file_out_1);

    FILE *fp = fopen(str,"r"), *fp1 = fopen(file_out_1,"w");
    if (!fp){
        fprintf(stderr,"Error opening File <%s> \n",str);
        return;
    }
    if (!fp1){
        fprintf(stderr,"Error opening File to Write Output <%s> \n",file_out_1);
        return;
    }
    char line[MAX_LINE_LENGTH];
    int b = 0, count, num;
    for (int i = 0;i<n;i++){
        count=0;
        while (fgets(line,sizeof(line),fp)){
            b = sscanf(line, "%d",&num);
            if (b>0 && num==(i)){count++;}
        }
        if (count>0){
            //sum += count;
            arr[i] = count;
            rewind(fp);
        }
        printf("i = %d, (i+1) = %d, arr[%d] = %d\n",i,(i+1),i,arr[i]);
        fprintf(fp1,"i = %d, (i+1) = %d, arr[%d] = %d\n",i,(i+1),i,arr[i]);
    }
    fclose(fp);
    fclose(fp1);
    printf("Kmeans Component Data Partition size saved in file <%s>\n",file_out_1);
    //token=NULL;

    return;
}

int sum_int_Vector(int *arr, int *size){
    int sum = 0;

    for (int i = 0;i<(*size);i++){
        sum += arr[i];

    }

    return sum;
}

void extract_kmeans_partition(char *str, double **data, double **data_partition, int *r_data, int *c_data, int *n_ind, int cnt_ind){

    FILE *fp = fopen(str,"r");
    if (fp==NULL){
        fprintf(stderr, "Error opening File <%s>.\n",str);
        return;
    }
    char line[MAX_LINE_LENGTH];
    int line_count=0, b=0,num,j=0;

    while (fgets(line,sizeof(line),fp)){
        b = sscanf(line,"%d",&num);
        if (b>0 && num==(*n_ind)){
            memcpy(data_partition[j],data[line_count],(*c_data)*sizeof(data[line_count]));

            //data_partition[j] = data[line_count];
            //for (int i = 0;i<(*c_data);i++){
            //data_partition[j][i] = data[line_count][i];
            //}
            j++;
            //line_count++;
            if (j>=cnt_ind){break;}
        }
        //if (b>0){line_count++;}
        line_count++;
        if (line_count>=(*r_data)){break;}
    }

    fclose(fp);
    return;
}

void extract_init_pars_value_file(char *str,double **par,int *n_index,int *col_par){

    FILE *fp = fopen(str,"r");
    if (!fp){
        fprintf(stderr, "Error opening File <%s>.\n",str);
        return;
    }

    double *par1;
    par1 = create_1D_array(col_par);
    init_1D_array(par1,col_par);


    char line[MAX_LINE_LENGTH];
    int count,b=0, status=0;
    double d1;
    char *token = NULL;
    while (fgets(line, sizeof(line), fp)){
        count = 0;
        token = strtok(line," ,;\t\n");                                                                      
        while (token!=NULL){
            b = sscanf(token,"%lf",&d1);
            if (b>0 && count<(*col_par) && ((count<(*col_par-3) && d1>=1.0)||(count>=(*col_par-3)&& d1>-0.9 && d1<0.9))){
                //if (b>0 && count<(*col_par) && (d1>=1.0 || (d1>-0.9 && d1<0.9))){
                //printf("%f %d\n",d1,count);
                par1[count]=d1;
                count++;
            }
            //count++;
            token = strtok(NULL," ,;\t\n");
            if (count==(*col_par)){status=1;break;}   
            }
            //line_count++;
            //if (line_count==(*r)){break;}
            if (status){break;}
        }
        fclose(fp);

        printf("Initial Parameter Values Extracted from Input File <%s>\n",str);
        printVector(par1,col_par);
        save_file_1D_data("Initial_Pars_Vector_file_Kmeans_MLE.out", (void *) par1, col_par, 'd');
        printf("Initial Parameter Values Extracted from Input File is saved in file <%s>\n","Initial_Pars_Vector_file_Kmeans_MLE.out");

        srand(time(NULL));

        for (int i = 0;i<(*n_index);i++){
            for (int j = 0;j<(*col_par);j++){
                //par[i][j] = (((i<(*n_index/2+1))?((j+1.0)/(*n_index-i)):((j+1.0)/(i+3.5)))*par1[j]) + par1[j];
                //par[i][j] = (((i<(*n_index/2-1))?((j+1.0)/(*n_index-i)):((j+1.0)/(i+3.5)))*par1[j]) + par1[j];

                if (j<6){
                    par[i][j] = 1.0 + (rand()/(RAND_MAX/(2.0 - (1.0))));
                } else {
                    par[i][j] = -0.9 + (rand()/(RAND_MAX/(0.9 - (-0.9))));
                }

            }
        }

        //printf("n_index = %d, col_par = %d\n",*n_index,*col_par);
        //char *str1 = "Kmeans_Initial_Pars_Values.out";
        //save_file_2D_data(str1, par, n_index, col_par, 'd');
        //printf("Initial Parameter Values for performing MLE on K-means Partition Data saved to file <%s>\n",str1);
        //str1=NULL;

        free_1D_array(par1);
        return;
    }


    void find_MLE_kmeans_group(char *str2, double **data, double **data_partition, int *r_data, int *c_data, int *index, int *n_index, double **par, int *n_mar, int *n_cop, char *str, int *col_par){
        /*
           extract_init_pars_value_file(str,par,n_index,col_par);
           printf("Initial Parameter Matrix\n");
           printMatrix(par,n_index,*n_index,col_par,0);

           str = "Kmeans_Initial_Pars_Values.out";
        //char *str1 = "Kmeans_Initial_Pars_Values.out";
        //save_file_2D_data(str1, (void **) par, n_index, col_par, 'd');
        save_file_dbl_2D_data(str, par, n_index, col_par);
        printf("Initial Parameter Values for performing MLE on K-means Partition Data saved to file <%s>\n",str);
        */
        char file_out_1[MAX_LINE_LENGTH],res[1024],res1[12];
        //strcpy(res, "./Kmeans_Partition_Data/Kmeans_partition_data_component_");

        //double **arr = &data_partition[0];
        for (int i = 0 ;i<(*n_index);i++){
            printf("*********************** At the Beginning Index[%d]=%d\n",i,index[i]);
            extract_kmeans_partition(str2, data, data_partition, r_data, c_data, &i, index[i]);

            printf("K-means Partition Data of Component = %d\n",(i+1));
            //sleep(3);
            printf("First few rows of K-means Data Partition of Component = %d\n",(i+1));
            printMatrix(data_partition, &index[i], 10,c_data,0);
            //sleep(3);
            printf("Last few rows of K-means Data Partition of Component = %d\n",(i+1));
            printMatrix(data_partition, &index[i], 10,c_data,1);
            //sleep(3);
            //printf("Index[%d]=%d\n",i,index[i]);
            strcpy(res,"");
            strcpy(file_out_1,"");
            strcpy(res1,"");
            //            strcpy(res,"./Kmeans_Partition_Data/Kmeans_partition_data_component_");
            strcpy(res,"./Kmeans_Partition_Data/");
            update_filename(str2,"_cluster","Kmeans_partition_data_component_",file_out_1);
            strcat(res,file_out_1);
            snprintf(res1,sizeof(res1),"%d",(i+1));
            strcat(res,res1);
            strcat(res,".out");
            strcpy(file_out_1,"");
            strcpy(file_out_1,res);
            //            update_filename(str2,"_cluster",res,file_out_1);
            //update_filename(str2,"_cluster",res,file_out_1);
            //save_file_2D_data(res, (void **) data_partition, &index[i], c_data, 'd');
            //            save_file_dbl_2D_data(res, data_partition, &index[i], c_data);
            save_file_dbl_2D_data(file_out_1, data_partition, &index[i], c_data);
            //            printf("Kmeans Partition Data of Component (%d) saved to file <%s>\n",i+1,res);
            printf("Kmeans Partition Data of Component (%d) saved to file <%s>\n",i+1,file_out_1);
            //data_partition = arr;

            //printf("col_par = %d\n",*col_par);
            //printVector(par[i],col_par);

            // Simultaneous Maximization based on New version of MLE
            findMLE(data_partition, index[i], *c_data, col_par, par[i]);

            // Conditional Maximization based on previous version of MLE
            //kmeans_MLE_CM(data_partition,&index[i],c_data,par[i],col_par,n_mar,n_cop);
            //sleep(3);
            init_2D_array(data_partition, r_data, c_data);
        }



        //printf("final Parameter Matrix after 2-step conditional Maximization\n");
        //printMatrix(par,n_index,*n_index,col_par,0);

        //arr=NULL;
        return;
    }

    // ****************** End of Function Definitions ********************************




    //************ Main Function *****************************

    int main(int argc, char *argv[]){

        if (argc != 5) {
            fprintf(stderr, "Usage: %s -d <Data File> -k <k-means Clustering Output File>\n", argv[0]);
            return EXIT_FAILURE;
        }

        char *kmeans_file = NULL;
        char *data_file = NULL;
        char *init_file = NULL;

        for (int i = 0; i < (argc); i++) {
            if (strcmp(argv[i], "-d") == 0) {
                if ((i+1)<argc){data_file = argv[i + 1];}
            } else if (strcmp(argv[i], "-k") == 0) {
                if ((i+1)<argc){kmeans_file = argv[i + 1];}
            }
            //else if (strcmp(argv[i], "-i") == 0) {
            //    if ((i+1)<argc){init_file = argv[i + 1];} 
            // }  
        }
        if (kmeans_file && data_file) {
            int row_data = 0,col_data = 0, row_kmeans=0,col_kmeans=0, row_init=0,col_init=0, n_comp=G, sum_comp=0, n_marg = N_MARGINAL, n_cop = N_COPULA, n_pam = NPAM;
            checkDim_file(kmeans_file, &row_kmeans, &col_kmeans);     
            checkDim_file(data_file, &row_data, &col_data);
            //checkDim_file(init_file, &row_init, &col_init);
            printf("Dimensions of Input Data File: Rows = %d, Columns = %d\n",row_data,col_data);
            printf("Dimensions of Input K-means File: Rows = %d, Columns = %d\n",row_kmeans,col_kmeans);
            //printf("Dimensions of Initial Values File: Rows = %d, Columns = %d\n",row_init,col_init);
            if (row_data!=row_kmeans || col_data != P){
                fprintf(stderr, "Either Wrong Data_File <%s> OR wrong Kmeans file <%s> argument provided.\n",data_file,kmeans_file);
                return EXIT_FAILURE;
            }
            //else if (col_init != n_pam){
            //    fprintf(stderr, "Wrong Initial Values File <%s> argument provided.\n",init_file);
            //    return EXIT_FAILURE;
            //}          

            int *ind;
            ind = create_1D_int_array(&n_comp);
            init_1D_int_array(ind, &n_comp);
            //print_int_Vector(ind,&(int){100});

            find_kmeans_comp_size(kmeans_file,ind,n_comp); 
            print_int_Vector(ind,&n_comp);
            sum_comp = sum_int_Vector(ind,&n_comp);
            printf("Total sizes of all k-means components = %d\n",sum_comp);
            if (row_data!=sum_comp){
                fprintf(stderr, "Either Wrong Data_File <%s> OR wrong Kmeans file <%s> argument provided.\n",data_file,kmeans_file);
                return EXIT_FAILURE;
            }

            double **data, **par, **data_partition;
            data = create_2D_array(&row_data, &col_data);
            createMatrix_file(data_file,data,&row_data,&col_data);
            //createMatrix(data_file,data);
            printf("First few rows of Data\n");
            printMatrix(data,&row_data,10,&col_data,0);
            printf("Last few rows of data\n");
            printMatrix(data,&row_data,10,&col_data,1);
            printf("n_comp=%d, n_pam=%d\n",n_comp,n_pam);
            par = create_2D_array(&n_comp, &n_pam);
            init_2D_array(par,&n_comp,&n_pam);
            data_partition = create_2D_array(&row_data, &col_data);
            init_2D_array(data_partition, &row_data, &col_data);

            find_MLE_kmeans_group(kmeans_file, data, data_partition, &row_data, &col_data, ind, &n_comp, par, &n_marg, &n_cop, init_file,&n_pam);


            printf("*********** Back to Main Function *******\n");
            //sleep(3);
            //printMatrix(data_partition, &row_data, ind[0],&col_data,0);
            //printf("Original Data \n");
            //sleep(3);
            //printMatrix(data, &row_data, ind[0],&col_data,0);
            printf("final Parameter Matrix after 2-step conditional Maximization on K-means Partition Data that will be initial values for EM algorithm.\n");
            printMatrix(par,&n_comp,n_comp,&n_pam,0);
            //sleep(3);

            //printMatrix(data_partition,&ind[0],20,&col_data,0);
            //printf("\n");
            //printMatrix(data_partition,&ind[0],20,&col_data,1);


            double *pi_init;
            pi_init = create_1D_array(&n_comp);
            init_1D_array(pi_init,&n_comp);
            for (int i = 0;i<n_comp;i++){
                pi_init[i] = (double)ind[i]/row_data;
            }

            printf("Initial Probability (pi) Component values of each component\n");
            printVector(pi_init,&n_comp);


            //kmeans_file="Kmeans_Pars_Values.out";
            char *kmeans_file_1="Kmeans_Pars_Values.out";
            //            init_file="Kmeans_Pi_values.out";
            char *init_file_1 = "Kmeans_Pi_values.out";
            char res1[500],res2[500];
            update_filename(kmeans_file,"_cluster",init_file_1,res1);
            update_filename(kmeans_file,"_cluster",kmeans_file_1,res2);

            //save_file_1D_data(init_file, (void *) pi_init, &n_comp, 'd');
            save_file_1D_data(res1, (void *) pi_init, &n_comp, 'd');
            //printf("Pi_Component Values saved to file <%s>\n",init_file);
            printf("Pi_Component Values saved to file <%s>\n",res1);
            //save_file_2D_data(kmeans_file_1, (void **) par, &n_comp, &n_pam, 'd');
            //            save_file_dbl_2D_data(kmeans_file, par, &n_comp, &n_pam);
            save_file_dbl_2D_data(res2, par, &n_comp, &n_pam);
            //            printf("Parameter Values saved to file <%s>\n",kmeans_file);
            printf("Parameter Values saved to file <%s>\n",res2);


            // Free Memory:
            free_2D_array(data,&row_data);
            free_2D_array(data_partition,&row_data);
            free_2D_array(par,&n_comp);
            //free_2D_array(data,&row_data);
            free_1D_array(pi_init);
            free_1D_int_array(ind);
            kmeans_file=NULL;
            data_file=NULL;
            //free_2D_array(data_partition,&row_data);
            init_file=NULL;
            kmeans_file_1=NULL;
            init_file_1=NULL;
        }
        else {
            fprintf(stderr, "Invalid arguments provided.\n");
            return EXIT_FAILURE;
        }


        /*
           const char *txt_file_path = "/home/user123/STAT6800_F24_Codes/Project/MLE_snedecorMural_RGBdata.2_v6.txt";
           int *row = (int *)malloc(sizeof(int)), *col = (int *)malloc(sizeof(int));
           if (row==NULL || col==NULL){
           printf("Either row or col pointer NULL or both; Memory allocation error; Exit Failure\n");
           return EXIT_FAILURE;
           }
         *row = 0; *col = 0;
         printf("Source of Data txt file\n");
         printf("%s\n",txt_file_path);
         printf("Rows = %d ; Columns = %d\n",*row,*col);

         checkDim(txt_file_path,row,col);
         printf("Fetched Dimensions from the Data txt file\n");

         printf("Rows = %d ; Columns = %d\n",*row,*col);

        // Allocating Pixel data in a 2d array

        double **matrix = (double **)malloc((*row) * sizeof(double *));
        if (matrix==NULL){
        printf("Data Matrix pointer NULL; Memory allocation error; Exit Failure\n");
        return EXIT_FAILURE;
        }
        for (int i = 0; i < (*row); i++) {
        matrix[i] = (double *)malloc((*col) * sizeof(double));
        if (matrix[i]==NULL){
        printf("Data Matrix Row(=%d) pointer NULL; Memory allocation error; Exit Failure\n",i);
        return EXIT_FAILURE;
        }
        }
        createMatrix(txt_file_path,matrix);

        printf("Head of Data Matrix, showing first %d rows\n",10);
        printMatrix(matrix,row,10,col,0);
        printf("Tail of Data Matrix, showing Last %d rows\n",10);
        printMatrix(matrix,row,10,col,1);

        ///// Create Partition of Original Data based on k-means clustering

        const char *kmean_file_path = "/home/user123/STAT6800_F24_Codes/Project/snedecorMural_Image_kmeans_cluster.out";

        for (int i = 0;i<G;i++){



        }


        // Free Memory
        for (int i = 0; i < (*row); i++) {
        free(matrix[i]);
        matrix[i] = NULL;
        }
        free(matrix);
        matrix=NULL;

        free(row);
        row=NULL;
        free(col);
        col=NULL;

*/

        return EXIT_SUCCESS;
    }
