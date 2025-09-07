CC = gcc

CFLAGS = -std=c17 -Wall -Wextra -pedantic -D_GNU_SOURCE -O3

OBJ1 = data_IO.o as241.o findKswamyGaussCopula3DNMM_v1.o Kumaraswamy.o nelder_mead_min_MLE3D.o 

OBJ2 = data_IO.o kmeans++.o kmeans.o util.o

all: testkmeans_v1 kmle em


testkmeans_v1: $(OBJ2) testkmeans++_v1.c
	$(CC) $(CFLAGS) $(OBJ2) -o testkmeans_v1 testkmeans++_v1.c -lm -lRmath -lgsl -lgslcblas

kmle: $(OBJ1) kmle.c
	$(CC) $(CFLAGS) $(OBJ1) -o kmle kmle.c -lm -lgsl -lgslcblas

em:	$(OBJ1) em.c
	$(CC) $(CFLAGS) $(OBJ1) -o em em.c -lm -lgsl -lgslcblas

clean:
	rm -rf $(OBJ) testkmeans_v1 kmle em *~ *.o

