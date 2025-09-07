//Code to compute the Joint MLE of all model parameters of a single component, which is applied to each one of the component obtained from K-means clustering algorithm.
//***** Here, data allocation and freeing Memory are done by functions defined in "array_MLE3D.h" not in "dataIO.h". ****



/*

   To compile: use the following commands.
   
gcc -c data_IO.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
gcc -c nelder_mead_min_MLE3D.c -Wall -Wextra -pedantic -std=c17 -lm -O3
gcc -c Kumaraswamy.c -Wall -Wextra -pedantic -std=c17 -lm -O3
gcc -c as241.c -Wall -Wextra -pedantic -std=c17 -lm -O3
gcc -c findKswamyGaussCopula3DNMM_v1.c -Wall -Wextra -pedantic -std=c17 -lm -O3

gcc -o kmle kmle.c data_IO.o Kumaraswamy.o as241.o nelder_mead_min_MLE3D.o findKswamyGaussCopula3DNMM_v1.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3



// To create executable 
gcc -o kmle kmle.c data_IO.o Kumaraswamy.o as241.o nelder_mead_min_MLE3D.o findKswamyGaussCopula3DNMM_v1.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3


// For Memory Leaks Compilation (For gdb or valgrind)
gcc -o kmle kmle.c data_IO.o Kumaraswamy.o as241.o nelder_mead_min_MLE3D.o findKswamyGaussCopula3DNMM_v1.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g

// To run valgrind
valgrind --tool=memcheck --leak-check=yes --show-reachable=yes --num-callers=20  --track-fds=yes --track-origins=yes -v ./kmle -d data_RGB_snedecorMural.txt -k ./data_RGB_snedecorMural_cluster.out

// For Memory Leaks Compilation (For gcc flag -fsanitize=address)
gcc -o kmle kmle.c data_IO.o Kumaraswamy.o as241.o nelder_mead_min_MLE3D.o findKswamyGaussCopula3DNMM_v1.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -g -fsanitize=address -fno-omit-frame-pointer

To execute:

./kmle -d <Data File> -k <k-means Clustering Output File>

Ex: ./kmle -d data_RGB_snedecorMural.txt -k ./data_RGB_snedecorMural_cluster.out

*/

#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include "array_MLE3D.h"
#include "findKswamyGaussCopula3DNMM_v1.h"
#include "nelder_mead_min_MLE3D.h"


// *********** Function Declarations *********************

int sum_int_Vector(int *arr, int *size);

void find_kmeans_comp_size(char *str, int *arr, int n);

void extract_kmeans_partition(char *str2, double **data, double **data_partition, int *r_data, int *c_data, int *n_ind, int cnt_ind);

void find_MLE_kmeans_group(char *str2, double **data, double **data_partition, int *r_data, int *c_data, int *index, int *n_index, double **par, int *col_par, double **init_par);

void extract_init_pars_value_file(char *str,double **par,int *n_index,int *col_par);



// *************** End of Function Declarations **************


// ************** Function Definitions *******************************


/* Function to find K-means cluster/component size from K-means Clustering Indicator file.*/
void find_kmeans_comp_size(char *str, int *arr, int n){
	char file_out_1[MAX_LINE_LENGTH];
	update_filename(str,"_cluster","Kmeans_cluster_freq_C_io.out",file_out_1);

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

/* Helper function to find sum total of an integer (or int ) vector or 1d-array.*/
int sum_int_Vector(int *arr, int *size){
	int sum = 0;

	for (int i = 0;i<(*size);i++){
		sum += arr[i];

	}

	return sum;
}

/* Helper function to extract data subset from original data corresponding to K-means clustering indicators.*/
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

/* This function was written to read Initial Parameters for Joint MLE from input file. Alternatively, initial parameters for Joint MLE was also randomly generated from respective parameter space. This function is NOT used currently.*/
void extract_init_pars_value_file(char *str,double **par,int *n_index,int *col_par){

	FILE *fp = fopen(str,"r");
	if (!fp){
		fprintf(stderr, "Error opening File <%s>.\n",str);
		return;
	}

	double *par1;
	//par1 = create_1D_array(col_par);
	MAKE_VECTOR(par1,(unsigned int)*col_par);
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
		save_file_1D_data("Initial_Pars_Vector_file_Kmeans_MLE_io.out", (void *) par1, col_par, 'd');
		printf("Initial Parameter Values Extracted from Input File is saved in file <%s>\n","Initial_Pars_Vector_file_Kmeans_MLE_io.out");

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

		//free_1D_array(par1);
		FREE_VECTOR(par1);
		return;
	}


	// Main Function to compute Joint MLE of each data partition obtained by K-means Clustering algorithm.
	void find_MLE_kmeans_group(char *str2, double **data, double **data_partition, int *r_data, int *c_data, int *index, int *n_index, double **par, int *col_par, double **init_par){

		char file_out_1[MAX_LINE_LENGTH],res[1024],res1[12];
		
		int num_size=0;

		for (int i = 0 ;i<(*n_index);i++){
			printf("*********************** At the Beginning Index[%d]=%d\n",i,index[i]);
			
			extract_kmeans_partition(str2, data, data_partition, r_data, c_data, &i, index[i]);

			printf("K-means Partition Data of Component = %d\n",(i+1));
			
			printf("First few rows of K-means Data Partition of Component = %d\n",(i+1));
			printMatrix(data_partition, &index[i], 10,c_data,0);
			printf("Last few rows of K-means Data Partition of Component = %d\n",(i+1));
			printMatrix(data_partition, &index[i], 10,c_data,1);

			//printf("Index[%d]=%d\n",i,index[i]);

			strcpy(res,"");
			strcpy(file_out_1,"");
			strcpy(res1,"");
			//strcpy(res,"./");
			update_filename(str2,"_cluster","Kmeans_partition_data_component_io",file_out_1);
			strcat(res,file_out_1);
			snprintf(res1,sizeof(res1),"%d",(i+1));
			strcat(res,res1);
			strcat(res,".out");
			strcpy(file_out_1,"");
			strcpy(file_out_1,res);

			save_file_dbl_2D_data(file_out_1, data_partition, &index[i], c_data);

			printf("Kmeans Partition Data of Component (%d) saved to file <%s>\n",i+1,file_out_1);
			
			num_size=index[i];
			double **data_sub;
			MAKE_MATRIX(data_sub,*c_data,num_size);
			for (int i = 0; i < num_size; i++){
				for (int j = 0; j < *c_data; j++){
					data_sub[j][i]=data_partition[i][j];
				}
			}
			//printf("******* Data_sub of Component %d ****\n",i+1);
			//printMatrix(data_sub, c_data,*c_data,&num_size,0);
			//printf("\n");		
			printf("%d  %d\n",num_size,*c_data);
			
			MLEKswamyGaussCopula3D(data_sub, num_size, *c_data, (unsigned int)num_size, par[i], init_par[i]); // Using updated MLE C code in <findKswamyGaussCopula3DNMM_v1.c> by Prof. Maitra on Aug 18, 2025, using NM C-version of R-optim.
			
			init_2D_array(data_partition, r_data, c_data); // init_2D_array() defined in <dataIO.h>
			FREE_MATRIX(data_sub);
		}
		return;
	}

	// ****************** End of Function Definitions ********************************




	//************ Main Function *****************************

	int main(int argc, char *argv[]){
		clock_t begin = clock();
		if (argc != 5) {
			fprintf(stderr, "Usage: %s -d <Data File> -k <k-means Clustering Output File>\n", argv[0]);
			return EXIT_FAILURE;
		}

		char *kmeans_file = NULL;
		char *data_file = NULL;
		//char *init_file = NULL;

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
			int row_data = 0,col_data = 0, row_kmeans=0,col_kmeans=0, n_comp=G, sum_comp=0, n_pam = NPAM; //n_marg = N_MARGINAL, n_cop = N_COPULA, row_init=0,col_init=0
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
			//ind = create_1D_int_array(&n_comp);
			MAKE_VECTOR(ind,n_comp);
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
			//data = create_2D_array(&row_data, &col_data);
			MAKE_MATRIX(data,row_data,col_data);
			createMatrix_file(data_file,data,&row_data,&col_data);
			//createMatrix(data_file,data);
			printf("First few rows of Data\n");
			printMatrix(data,&row_data,10,&col_data,0);
			printf("Last few rows of data\n");
			printMatrix(data,&row_data,10,&col_data,1);
			printf("n_comp=%d, n_pam=%d\n",n_comp,n_pam);
			//par = create_2D_array(&n_comp, &n_pam);
			MAKE_MATRIX(par,n_comp,n_pam);
			init_2D_array(par,&n_comp,&n_pam);
			//data_partition = create_2D_array(&row_data, &col_data);
			MAKE_MATRIX(data_partition,row_data,col_data);
			init_2D_array(data_partition, &row_data, &col_data);
			//double **init_par = create_2D_array(&n_comp, &n_pam);
			double **init_par;
			MAKE_MATRIX(init_par,n_comp,n_pam);
			init_2D_array(init_par,&n_comp,&n_pam);



			find_MLE_kmeans_group(kmeans_file, data, data_partition, &row_data, &col_data, ind, &n_comp, par, &n_pam,init_par); // Call to function to compute MLE of K-means components.


			printf("Initial parameter estimates for computing the Joint MLE of a single component, across all K-means components\n");
			printMatrix(init_par,&n_comp,n_comp,&n_pam,0);
			printf("final Parameter Matrix after Simultaneous Maximization or 2-step conditional Maximization on K-means Partition Data that will be initial values for EM algorithm.\n");
			printMatrix(par,&n_comp,n_comp,&n_pam,0);
			//sleep(3);

			//printMatrix(data_partition,&ind[0],20,&col_data,0);
			//printf("\n");
			//printMatrix(data_partition,&ind[0],20,&col_data,1);


			double *pi_init;
			//pi_init = create_1D_array(&n_comp);
			MAKE_VECTOR(pi_init,n_comp);
			init_1D_array(pi_init,&n_comp);
			for (int i = 0;i<n_comp;i++){
				pi_init[i] = (double)ind[i]/row_data;
			}

			printf("Initial Probability (pi) Component values of each component\n");
			printVector(pi_init,&n_comp);


			//kmeans_file="Kmeans_Pars_Values.out";
			char *kmeans_file_1="Kmeans_Pars_Values_io.out";
			//            init_file="Kmeans_Pi_values.out";
			char *init_file_1 = "Kmeans_Pi_values_io.out";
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
			printf("Final Parameter Values from Joint MLE of K-means Components saved to file <%s>\n",res2);

			strcpy(res2,"");
			update_filename(kmeans_file,"_cluster","Kmeans_Initial_Pars_Values_io.out",res2);
			save_file_dbl_2D_data(res2, init_par, &n_comp, &n_pam);
			printf("Initial Parameter Values from Joint MLE of K-means Components saved to file <%s>\n",res2);

			// Free Memory:
			//free_2D_array(init_par,&n_comp);
			FREE_MATRIX(init_par);
			//free_2D_array(data,&row_data);
			FREE_MATRIX(data);
			//free_2D_array(data_partition,&row_data);
			FREE_MATRIX(data_partition);
			//free_2D_array(par,&n_comp);
			FREE_MATRIX(par);
			//free_2D_array(data,&row_data);
			//free_1D_array(pi_init);
			FREE_VECTOR(pi_init);
			//free_1D_int_array(ind);
			FREE_VECTOR(ind);
			kmeans_file=NULL;
			data_file=NULL;
			//free_2D_array(data_partition,&row_data);
			//init_file=NULL;
			kmeans_file_1=NULL;
			init_file_1=NULL;
		}
		else {
			fprintf(stderr, "Invalid arguments provided.\n");
			return EXIT_FAILURE;
		}
		clock_t end = clock();
		printf("\n \"Parameter estimation of K-means component's Joint MLE\" Program's total Execution Time in seconds = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);
		return EXIT_SUCCESS;
	}
