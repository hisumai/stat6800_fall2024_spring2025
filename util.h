#ifndef _UTIL_H
#define _UTIL_H

#include <stdlib.h>
#include <stdio.h>
#define MATHLIB_STANDALONE 1
#include <Rmath.h>
#include <time.h>

#include "constants_kmeans.h"
#include "kmeans.h"
#include "array_kmeans.h"


/**
 * Simple mathematical functions.
 */
#define SQ(x) ((x) * (x)) 
#define MIN(a, b) ((a) < (b) ? (a) : (b))
#define MAX(a, b) ((a) > (b) ? (a) : (b))
#define SQ(x) ((x) * (x))
#define LTINDEX(k, l) ((MAX(k, l) * (MAX(k, l) + 1))/2 + MIN(k, l))
#define LLTINDEX(k, l) (LTINDEX(k - 1, l))
#define CMAJOR_INDEX(i, j, n)   (n*j+i)
#define STD_UNIF runif(0.0, 1.0)

enum {NO_ERROR,
	MEMORY_ALLOCATION_ERROR,	/*!< failure to allocate memory */
	INVALID_COMMAND_LINE,		/*!< user misuse of command line */
	FILE_OPEN_ERROR,		/*!< failure to open file */
	FILE_FORMAT_ERROR,		/*!< unexpected file format */
	FILE_WRITE_ERROR,		/*!< failure to write to file */
	UNDERFLOW_ERROR,		/*!< indicates potential underflow */
	SINGULAR_MATRIX,		/*!< sigular matrix */
	INTERNAL_ERROR,			/*!< any other error */
	NUMBER_OF_ERRORS
};

enum {	MUTUAL_INFORMATION,		/*!< see Romano2014 */
	NORMALIZED_MUTUAL_INFORMATION,	/*!< see Vinh2010: really scaled */
	ADJUSTED_MUTUAL_INFORMATION,	/*!< see Vinh2010 */
	STANDARDIZED_MUTUAL_INFORMATION,/*!< don't know */
	VARIATION_OF_INFORMATION,	/*!< see Meila2007 */
	NUMBER_OF_INFORMATION_MEASURES
};

enum {	NO_MI_SCALING,		/*!< no scaling of mutual information */
	MIN_SCALING,		/*!< min(h(a),h(b)) */
	GEOMETRIC_MEAN_SCALING,	/*!< sqrt(h(a)*h(b)) */
	MEAN_SCALING,		/*!< (h(a)*h(b))/2 */
	MAX_SCALING,		/*!< max(h(a),h(b)) */
	JOINT_ENTROPY_SCALING,	/*!< h(a,b) */
	NUMBER_OF_SCALING_METHODS
};

enum {	RAND_INDEX,
	ADJUSTED_RAND_INDEX,
	E_INDEX,
	NUMBER_OF_INDICES
};

#define NO_EXIT 0	/* do not let called function exit */
#define DO_EXIT 1	/* induce a called function to exit */

extern const char *error_string[];


/**
 * Convert upper triangle symmetric matrix indices to vector index.
 *
 * @param n size of matrix
 * @param i row index
 * @param j index, must have j>i
 * @return index of same position in row-order vector
 */
#define VINDEX(n, i, j) (                                     \
	(i) < (j)                                             \
		? (j) + (i) * (n) - ((i) + 1) * ((i) + 2) / 2 \
		: (i) + (j) * (n) - ((j) + 1) * ((j) + 2) / 2 \
)


/**
 * Convert vector index to upper triangle indices.
 *
 * @param n size of matrix
 * @param i row index
 * @param j column index
 * @param ij vector index
 */
#define RINDEX(n, i, j, ij) do {                \
	SIZE_T NADD = n - 1, NINDEX = 0;           \
	for (i = 0;                             \
		ij >= NINDEX + NADD;             \
		i++, NINDEX += NADD, NADD--);   \
	j = i + ij - NINDEX + 1;                       \
} while (0)

/**
 * Generic matrix object.  When you need to operate on a matrix using generic
 * functions, like random samplers, that use call-backs to check user-required
 * conditions, can pass this object around as a void pointer.  It currently
 * just provides the data and the number of columns.
 */
struct data_obj {
	double **x;	/*!< data matrix */
	SIZE_T p;	/*!< number of columns in matrix */
};

typedef double (*object_distance_function)(SIZE_T, SIZE_T, void *);
typedef double (*distance_function)(double *, double *, SIZE_T);

/* distance calculations */
double estimate_average_pairwise_distance(object_distance_function dist, SIZE_T n, SIZE_T max_iter, double epsilon, void *obj);
double sqdist(double *x, double *y, SIZE_T p);
double dist(double *x, double *y, SIZE_T p);
double sq_norm(double *, SIZE_T);
double l1norm(double *x, double *y, SIZE_T p);
double normalized_dist(double *x, double *y, double *omega, SIZE_T p);

/* data transformation */
int unstandardize_data(double **x, SIZE_T n, SIZE_T p,  double *mu, double *sd);
int standardize_data(double **x, SIZE_T n, SIZE_T p, double **in_mu, double **in_sd, int transform_data, int scaling);

SIZE_T minindex(double *x, SIZE_T n);
int unique_points(SIZE_T *y, SIZE_T i, void *d);
int shuffle(SIZE_T *array, SIZE_T n);

/* k-means-related */
int check_wss(SIZE_T, SIZE_T, double *, double *, double *, SIZE_T *, SIZE_T *, double *, SIZE_T *, SIZE_T *);
void reset_wss(double *w, SIZE_T k);
SIZE_T null_cluster_downgrade(double **x, double **centers, SIZE_T n, SIZE_T p, SIZE_T k, double *dis, SIZE_T *sd_idx, int free);
double mutual_information(SIZE_T *iclass_assigned, SIZE_T *iclass_true, SIZE_T n, SIZE_T k_true, SIZE_T k_assigned, int, int);
double bhi(SIZE_T *iclass, SIZE_T *iclass_true, SIZE_T n, SIZE_T K);
double adj_rand(SIZE_T *iclass_inferred, SIZE_T *iclass_true, SIZE_T n, SIZE_T k_inferred, SIZE_T k_true, int rand_type);
void compute_global_mean(double *mu, double **x, SIZE_T n, SIZE_T p);
void compute_means(double **mu, double **x, SIZE_T *iclass, SIZE_T *nclass, SIZE_T n, SIZE_T K, SIZE_T p);

int error(int errnum, int do_exit, const char *filename, const char *fxn_name, int line_no, const char *message, ...);

char *string_copy(const char *);

/* io-related */
int check_newline(FILE *finp, const char *filename, const char *file, const char *fxn_name, int line_no);
char *make_full_filename(const char *path, const char *name);
const char *remove_path(const char *fullPath);	/* from optlist version 3 */
SIZE_T subsample_size(SIZE_T, SIZE_T, SIZE_T, double, double);

double elapsed_seconds(struct timespec *x);
void mark_time(struct timespec *x);

#endif
