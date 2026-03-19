#include "kmeans_MLE_v1.h"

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
	//par1 = create_1D_array(col_par);
	MAKE_VECTOR(par1,*col_par); // defined in <array_sep25.h>
	init_1D_array(par1,col_par); //defined in <data_IO.h>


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

		//free_1D_array(par1);
		FREE_VECTOR(par1); //defined in <array_sep25.h>
		return;
	}


	//  void find_MLE_kmeans_group(char *str2, double **data, double **data_partition, int *r_data, int *c_data, int *index, int *n_index, double **par, int *n_mar, int *n_cop, char *str, int *col_par, double **init_par){

	void find_MLE_kmeans_group(char *str2, double **data, double **data_partition, int *r_data, int *c_data, int *index, int *n_index, double **par, int *col_par, double **init_par){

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

		int num_size=0;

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

			// Simultaneous Maximization based on Changed Tolerances in the Original version of Nelder-Mead Code.
			// findMLE(data_partition, index[i], *c_data, col_par, par[i],init_par[i]); // Using C-version of R-optim()
			//findMLE_gsl1(data_partition, index[i], *c_data, col_par, par[i],init_par[i]); // Using GSL library
			//findMLE_new1(data_partition, index[i], *c_data, col_par, par[i],init_par[i]); // Using New Nelder-Mead Code.

			//printf("******* Original Data Partition of Component %d ****\n",i+1);
			//printMatrix(data_partition, &index[i],index[i],c_data,0);


			num_size=index[i];
			double **data_sub; //=create_2D_array(c_data,&num_size);
			// For creating transposed data of dimensions (3xn_k), where n_k is the sample size of kth component.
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



			MLEKswamyGaussCopula3D_v1(data_sub, (unsigned int)num_size, par[i], init_par[i]); //Using updated MLE C code in <findKswamyGaussCopula3DNMM1_v1.c> by Prof. Maitra on Sep, 2025, using NM C-version of R-optim.

			MLEKswamyGaussCopula3D(data_sub, (unsigned int)num_size, par[i]); // This is simply to verify the results with the above function.

			init_2D_array(data_partition, r_data, c_data); // defined in <data_IO.h>
			FREE_MATRIX(data_sub); //defined in <array_sep25.h> file.
		}



		return;
	}

	// Function to create a new node
	struct node* createNode(int data) {
		struct node* newNode = (struct node*)malloc(sizeof(struct node));
		newNode->data = data;
		newNode->next = NULL;
		return newNode;
	}

	// Function to insert a node at the beginning of the list
	void insertAtBeginning(struct node** headRef, int data) {
		struct node* newNode = createNode(data);
		newNode->next = *headRef;
		*headRef = newNode;
	}

	// Function to print the singly linked list
	void printList(struct node* head) {
		struct node* temp = head;
		while (temp != NULL) {
			printf("%d ", temp->data);
			temp = temp->next;
		}
		printf("\n");
	}


	int searchlist(int key, struct node *head){
		struct node *temp = head;
		while(temp != NULL) {
			if (temp->data == key) {
				return 1;
			}
			temp=temp->next;
		}
		return 0;
	}

	void deleteList(struct node* curr) {

		// Base case: If the list is empty, return
		if (curr == NULL) {
			return;
		}
		// Recursively delete the next node
		deleteList(curr->next);

		// Delete the current node
		free(curr);
		return;
	}

	int count_groups_file(const char *file_path){


		FILE *fp1;
		fp1 = fopen(file_path,"r");
		if (fp1==NULL) {
			fprintf(stderr, "Error opening file: %s\n", file_path);
			return EXIT_FAILURE;
		}

		char line[MAX_LINE_LENGTH];
		int b = 0, count=0, d1, flag;
		char *token = NULL;

		// Initialize an empty singly linked list
		struct node* head = NULL;

		while (fgets(line, sizeof(line), fp1)) {
			flag=0;
			token = strtok(line," ,;\t\n");
			while (token!=NULL){
				b = sscanf(line, "%d", &d1);
				if (b>0){
					if (searchlist(d1,head)){
						flag = 1;
					}
					if (!flag) {insertAtBeginning(&head, d1);count++;}
				}
				token = strtok(NULL," ,;\t\n");
			}
		}
		fclose(fp1);
		deleteList(head);
		return count;
	}

