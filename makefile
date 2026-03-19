CC = gcc

CFLAGS = -std=c17 -Wall -Wextra -pedantic -D_GNU_SOURCE -O3

OBJ1 = data_IO.o nelder_mead_min_sep25.o Kumaraswamy_sep25.o as241_sep25.o kmeans_sep25.o util_sep25.o kmeans++_sep25.o image_quantization.o findKswamyGaussCopula3DNMM1_v1.o 

OBJ2 = data_IO.o kmeans_sep25.o kmeans++_sep25.o util_sep25.o

OBJ3 = data_IO.o as241_sep25.o compute.o 

OBJ4 = data_IO.o kmeans_MLE_v1_wo_main.o findKswamyGaussCopula3DNMM1_v1.o Kumaraswamy_sep25.o as241_sep25.o nelder_mead_min_sep25.o

#OBJ5 = data_IO.c as241.o nelder_mead_min.o compute.o marginal_v1.o nelder_mead_min_MLE3D.o nelder_mead_new_v1.o MLE_new_v1.o 

OBJ5 = data_IO.o findKswamyGaussCopula3DNMM1_v1.o nelder_mead_min_sep25.o Kumaraswamy_sep25.o as241_sep25.o

OBJ6 = data_IO.o

EXEC = testkmeans++_v1 kmeans_MLE_v1 em cluster_mat metrics kmeans_cluster_mat read_png simulate

RM_OBJS = data_IO.o compute.o nelder_mead_min_sep25.o Kumaraswamy_sep25.o as241_sep25.o kmeans_sep25.o util_sep25.o kmeans++_sep25.o image_quantization.o findKswamyGaussCopula3DNMM1_v1.o kmeans_MLE_v1_wo_main.o

all: $(EXEC)


testkmeans++_v1: $(OBJ2) testkmeans++_v1.c
	$(CC) $(CFLAGS) $(OBJ2) -o testkmeans++_v1 testkmeans++_v1.c -lm -lRmath -lgsl -lgslcblas

kmeans_MLE_v1: $(OBJ1) kmeans_MLE_v1.c
	$(CC) $(CFLAGS) $(OBJ1) -o kmeans_MLE_v1 kmeans_MLE_v1.c -lm -lgsl -lgslcblas -lRmath -lpng

kmeans_MLE_v1_io: $(OBJ1) kmeans_MLE_v1_io.c
	$(CC) $(CFLAGS) $(OBJ1) -o kmeans_MLE_v1_io kmeans_MLE_v1_io.c -lm -lgsl -lgslcblas -lRmath -lpng

EM_new_v2:	$(OBJ1) EM_new_v2.c
	$(CC) $(CFLAGS) $(OBJ1) -o EM_new_v2 EM_new_v2.c -lm -lgsl -lgslcblas -lRmath -lpng

em: $(OBJ1) em.c
	$(CC) $(CFLAGS) $(OBJ1) -o em em.c -lm -lgsl -lgslcblas -lRmath -lpng

cluster_mat: $(OBJ3) cluster_mat.c
	$(CC) $(CFLAGS) $(OBJ3) -o cluster_mat cluster_mat.c -lm -lgsl -lgslcblas -lpng

metrics: $(OBJ4) metrics.c
	$(CC) $(CFLAGS) $(OBJ6) -o metrics metrics.c -lm -lgsl -lgslcblas

kmeans_cluster_mat: $(OBJ4) kmeans_cluster_mat.c
	$(CC) $(CFLAGS) $(OBJ4) -o kmeans_cluster_mat kmeans_cluster_mat.c -lm -lgsl -lgslcblas -lpng

#readwrite_png: $(OBJ4) readwrite_png.c
#	$(CC) $(CFLAGS) $(OBJ6) -o readwrite_png readwrite_png.c -lgsl -lgslcblas -lpng

read_png: $(OBJ4) readwrite_png_v1.c
	$(CC) $(CFLAGS) $(OBJ6) -o read_png readwrite_png_v1.c -lgsl -lgslcblas -lpng

simulate: $(OBJ5) simulate.c
	$(CC) $(CFLAGS) $(OBJ5) -o simulate simulate.c -lm -lgsl -lgslcblas


clean:
	rm -f $(RM_OBJS) $(EXEC) 

