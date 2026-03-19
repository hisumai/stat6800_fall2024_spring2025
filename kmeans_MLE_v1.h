/* Functions used by source file <kmeans_MLE_v1.c>. */

#ifndef KMEANS_MLE_V1_H
#define KMEANS_MLE_V1_H

#include "header_files.h"
#include "constants.h"
#include "data_IO.h"
#include "compute.h"
#include "MLE_new_v1.h"
#include "nelder_mead_min_sep25.h" /* Shared from Prof. Maitra's MLE C code on Sep 09, 2025. */
#include "findKswamyGaussCopula3DNMM1_v1.h" /* Shared from Prof. Maitra's MLE C code on Sep 09, 2025. */
#include "array_sep25.h" /* Shared from Prof. Maitra's MLE C code on Sep 09, 2025. */

// *********** Function Declarations *********************

void find_kmeans_comp_size(char *str, int *arr, int n);

int sum_int_Vector(int *arr, int *size);

void extract_kmeans_partition(char *str, double **data, double **data_partition, int *r_data, int *c_data, int *n_ind, int cnt_ind);

void extract_init_pars_value_file(char *str,double **par,int *n_index,int *col_par);

void find_MLE_kmeans_group(char *str2, double **data, double **data_partition, int *r_data, int *c_data, int *index, int *n_index, double **par, int *col_par, double **init_par);

struct node {
	int data;
	struct node *next;
};

// Function to create a new node
struct node* createNode(int data);

// Function to insert a node at the beginning of the list
void insertAtBeginning(struct node** headRef, int data);

// Function to print the singly linked list
void printList(struct node* head);

int searchlist(int key, struct node *head);

void deleteList(struct node* curr);

int count_groups_file(const char *file_path);

// *************** End of Function Declarations **************

#endif

