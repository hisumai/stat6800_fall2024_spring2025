/*
 * Code to simulate a dataset given the command-line arugments of sample size and number of variables, to randomly generate data from Gaussian Copula with Kumaraswamy Marginal Distribution.
 *
 * // To compile to a (.o) object file.
 * gcc -c simulate.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 *
 * // To create debugging symbols for gnu or valgrind
 * gcc -c simulate.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g
 * OR
 * gcc -o simulate simulate.c data_IO.o marginal.o MLE_new.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g
 * 
 * // To use -fsanitize=address flag
 * gcc -o simulate simulate.c data_IO.o marginal.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -fsanitize=address -fno-omit-frame-pointer
 *
 * // To create executable file.
 * gcc -o simulate simulate.c data_IO.o marginal.o compute.o nelder_mead_min.o MLE_new.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 * //gcc -o simulate simulate.c data_IO.o marginal.o MLE_new.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
 *
 * // To use valgrind
 * valgrind --tool=memcheck --leak-check=yes --show-reachable=yes --num-callers=20  --track-fds=yes --track-origins=yes -v ./simulate -n <Integer> -p <Integer>
 * 
 *
 *
 * */





#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include "marginal.h"
#include "MLE_new_v1.h"

double **simulateData(double **data, int n, int col, double *alpha, double *beta, double *rho){
    double **rmat = create_2D_array(&col,&col);
    gen_Diag_Mat(rmat,&col,&col,1);
    rmat[0][1] = rmat[1][0] = rho[0];
    rmat[0][2] = rmat[2][0] = rho[1];
    rmat[1][2] = rmat[2][1] = rho[2];
    rMarginalGaussianCopula(data, n, col, alpha, beta, rmat);
    free_2D_array(rmat,&col);
    return data;
}

int main(int argc, char *argv[]){
    if (argc != 5) {
        fprintf(stderr, "Usage: %s -n <Sample Size Integer> -p <Number of Column Integer>\n", argv[0]);
        return EXIT_FAILURE;
    }

    int n,col,b1=0,b2=0;
    for (int i = 0; i < (argc); i++) {
        if (strcmp(argv[i], "-n") == 0) {
            if ((i+1)<argc){b1=sscanf(argv[i + 1],"%d",&n);}
        } else if (strcmp(argv[i], "-p") == 0) {
            if ((i+1)<argc){b2=sscanf(argv[i + 1],"%d",&col);}
        }
    }
    if (b1!=1 || b2!=1){
        fprintf(stderr,"Integer arguments required\n");
        return EXIT_FAILURE;
    } else if (n<=0 || col<=0){
        fprintf(stderr,"Both Integers Must be Positive\n");
        return EXIT_FAILURE;
    }
    printf("n = %d; p = %d\n",n,col);
    struct timeval tv;
    gettimeofday(&tv,0);
    unsigned long newSeed = tv.tv_sec + tv.tv_usec;
    const gsl_rng_type * T;
    gsl_rng * r;
    gsl_rng_env_setup();
    T = gsl_rng_ranlxs2;
    //T = gsl_rng_taus2;
    r = gsl_rng_alloc(T);
    gsl_rng_set(r, newSeed);
    printf("generator type: %s\n", gsl_rng_name(r));
    printf("Default seed = %lu\n", gsl_rng_default_seed);
    printf("New seed value = %lu\n",newSeed);
    double *alpha = create_1D_array(&col);
    double *beta = create_1D_array(&col);
    double *rho = create_1D_array(&col);
    for (int i = 0;i<col;i++){
        alpha[i] = 1 +  gsl_rng_uniform_pos(r);
        beta[i] = 1 +  gsl_rng_uniform_pos(r);
    }
    int tmpSize;
    tmpSize = (col+1)*col;
    double *tmp_rnorm_vec = create_1D_array(&tmpSize);
    for (int i = 0;i<tmpSize;i++){
        tmp_rnorm_vec[i] = gsl_ran_ugaussian(r);
    }
    printf("Random N(0,1) vector values\n");
    printVector(tmp_rnorm_vec,&tmpSize);
    tmpSize = col+1;
    double **temp = create_2D_array(&tmpSize,&col);
    for (int i = 0;i<col;i++){
        for (int j = 0;j<tmpSize;j++){
            temp[j][i] = tmp_rnorm_vec[j+3*i];
        }
    }
    double *tmp1 = create_1D_array(&tmpSize), *tmp2 = create_1D_array(&tmpSize);
    for (int i = 0;i<(col-1);i++){
        for (int k = i+1;k<col;k++){
            for (int j = 0;j<tmpSize;j++){
                tmp1[j] = temp[j][i];
                tmp2[j] = temp[j][k];
            }
            rho[(k==(col-1)&&(i==(col-2)))?(k):(i)] = gsl_stats_correlation(tmp1, 1, tmp2, 1, (size_t)tmpSize);
        }
    }
    printf("True Population Parameters for Data Simulation\n");
    printf("Alpha Parameter\n");
    printVector(alpha,&col);
    printf("Beta Parameter\n");
    printVector(beta,&col);
    printf("Rho Parameter\n");
    printVector(rho,&col);
    double **sim_data = create_2D_array(&n,&col);
    sim_data = simulateData(sim_data, n, col, alpha, beta, rho);
    printf("Head of Simulated Data as follows\n");
    printMatrix(sim_data,&n,20,&col,0);
    printf("Tail of Simulated Data as follows\n");  
    printMatrix(sim_data,&n,20,&col,1);


    time_t now = time(NULL);
    struct tm *t = localtime(&now);
    char timestamp[30];
    strftime(timestamp, sizeof(timestamp), "%Y-%b-%d_%H-%M-%S", t);

    strcat(timestamp,".out");
    //printf("timestamp = %s\n",timestamp);
    char filename[100], *str="data_RGB_simulate" ;
    update_filename(str,NULL,timestamp,filename);
    //printf("file = %s\n",filename);
    //FILE *fp = fopen(filename,"w");
    //if (fp==NULL){
    //   fprintf(stderr, "Error opening the file: <%s>\n",filename);
    //  return EXIT_FAILURE;
    //}
    //fprintf(fp,"True Parameter alpha = ");
    save_file_string_data_mode(filename, "True Parameter alpha = ", 0, 0);
    save_file_1D_data_mode(filename, (void *)alpha, &col, 'd',1);
    //save_file_dbl_1D_data_mode(filename, alpha, &col,1);
    //fprintf(fp,"\nTrue Parameter beta = ");
    save_file_string_data_mode(filename, "True Parameter beta = ", 0, 1);
    save_file_1D_data_mode(filename, (void *)beta, &col, 'd',1);
    //fprintf(fp,"\nTrue Parameter rho = ");
    save_file_string_data_mode(filename, "True Parameter rho = ", 0, 1);
    save_file_1D_data_mode(filename, (void *)rho, &col, 'd',1);
    //fprintf(fp,"\nSimulated Data as follows.\n");
    //fprintf(fp, "%s %s %s\n","red","green","blue");
    //fclose(fp);
    //    save_file_dbl_2D_data("data_RGB_simulate.out", sim_data, &n, &col);
    save_file_string_data_mode(filename, "Simulated Data as follows.", 1, 1);
    save_file_string_data_mode(filename, "red  green  blue", 1, 1);
    save_file_dbl_2D_data_mode(filename, sim_data, &n, &col,1);
    //    printf("Simulated Data save to file <%s>\n","data_RGB_simulate.out");
    printf("Simulated Data save to file <%s>\n",filename);
    printf("Maximum Likelihood Estimation on the simulated is as follows...\n");
    int npam = col*3;
    findMLE(sim_data, n, col, &npam, NULL);


    //Free Memory
    free_2D_array(sim_data,&n);
    free_1D_array(tmp1);
    free_1D_array(tmp2);
    free_2D_array(temp,&tmpSize);
    free_1D_array(tmp_rnorm_vec);
    free_1D_array(alpha);
    free_1D_array(beta);
    free_1D_array(rho);
    gsl_rng_free(r);
    t = NULL;
    str=NULL;
    return EXIT_SUCCESS;
}
