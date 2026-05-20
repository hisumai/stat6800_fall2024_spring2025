CC = gcc

# CFLAGS = -std=c17 -Wall -Wextra -pedantic -O3 -lm -lpng -lRmath -D_GNU_SOURCE

CFLAGS = -std=c17 -Wall -Wextra -pedantic -O3 -D_GNU_SOURCE

# For checking memory leaks with gcc flags.
CFLAGS_dbg = -std=c17 -Wall -Wextra -pedantic -O0 -D_GNU_SOURCE -g -fsanitize=address -fno-omit-frame-pointer -fno-common

# For checking memomry leaks with valgrind
CFLAGS_dbg_vg = -std=c17 -Wall -Wextra -pedantic -O0 -D_GNU_SOURCE -g

# http://www.network-theory.co.uk/docs/gccintro/gccintro_27.html to allow for GNU C library extensions, in this case, using M_PI */

OBJ1 = as241.o findKswamyGaussCopula3DNMM.o Kumaraswamy.o nelder_mead_min.o 

OBJ = readwriteconvert.o kmeans++.o kmeans.o image_quantization.o util.o as241.o findKswamyGaussCopula3DNMM1.o kmeans_mle.o Kumaraswamy.o nelder_mead_min1.o data_IO.o

OBJ3 = nelder_mead_min_sep25.o findKswamyGaussCopula3DNMM1_v1.o em1.o

OBJ2 = readwriteconvert.o kmeans++.o kmeans.o image_quantization.o util.o as241.o kmeans_mle.o Kumaraswamy.o nelder_mead_min1.o data_IO.o

OBJ3_DBG = nelder_mead_min_sep25_dbg.o findKswamyGaussCopula3DNMM1_v1_dbg.o em1_dbg.o

OBJ2_DBG = readwriteconvert_dbg.o kmeans++_dbg.o kmeans_dbg.o image_quantization_dbg.o util_dbg.o as241_dbg.o kmeans_mle_dbg.o Kumaraswamy_dbg.o nelder_mead_min1_dbg.o data_IO_dbg.o

#all: mainPNGcq mainfindMLEGCK mainPNGcq2

all: mainPNGcq mainPNGcq2 mainPNGcq2g
#  mainfindMLEGCK3D

mainPNGcq: $(OBJ) mainPNGcq1.c 
	$(CC) $(CFLAGS) $(OBJ) -o mainPNGcq mainPNGcq1.c -lm -lpng -lRmath -lgsl -lgslcblas

mainPNGcq2: $(OBJ2) $(OBJ3) mainPNGcq2.c
	$(CC) $(CFLAGS) $(OBJ2) $(OBJ3) -o mainPNGcq2 mainPNGcq2.c -lm -lpng -lRmath -lgsl -lgslcblas

### For checking memory leak with gcc flags 
#%_dbg.o: %.c
#	$(CC) $(CFLAGS_dbg) -c $< -o $@

#mainPNGcq2g: $(OBJ2_DBG) $(OBJ3_DBG) mainPNGcq2.c
#	$(CC) $(CFLAGS_dbg) $(OBJ2_DBG) $(OBJ3_DBG) -o mainPNGcq2g mainPNGcq2.c -lm -lpng -lRmath -lgsl -lgslcblas

### For checking memory leak with valgrind
%_dbg.o: %.c
	$(CC) $(CFLAGS_dbg_vg) -c $< -o $@

mainPNGcq2g: $(OBJ2_DBG) $(OBJ3_DBG) mainPNGcq2.c
	$(CC) $(CFLAGS_dbg_vg) $(OBJ2_DBG) $(OBJ3_DBG) -o mainPNGcq2g mainPNGcq2.c -lm -lpng -lRmath -lgsl -lgslcblas


# mainfindMLEGCK3D:	$(OBJ1) mainfindMLEGCK3D.c 
#	$(CC) $(CFLAGS) $(OBJ1) -o mainfindMLEGCK3D mainfindMLEGCK3D.c -lm -lRmath

# mainfindMLEGCK:	$(OBJ1) mainfindMLEGCK.c 
#	$(CC) $(CFLAGS) $(OBJ1) -o mainfindMLEGCK mainfindMLEGCK.c -lm -lRmath

clean:
	 rm -rf *.o mainPNGcq mainPNGcq2 mainPNGcq2g *~
	#rm -rf *.o mainfindMLEGCK mainfindMLEGCK3D *~

