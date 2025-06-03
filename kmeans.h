#ifndef KMEANS_H
#define KMEANS_H

#include "constants_kmeans.h"

/* Default maximum number of K-means iterations.
 * The user can specify any number of maximum iterations when calling 
 * #kmeans(), but for consistency across the code, this define can be 
 * used.
 */
#define MAX_KMEANS_ITERATIONS	1000

/**
 * Errors produced by kmeans().
 */
enum {
	KMEANS_NO_ERROR,		/*!< error-free condition */
	KMEANS_NULL_CLUSTER_ERROR,	/*!< K-means produced null cluster */
	KMEANS_CALLER_INPUT_ERROR,	/*!< invalid caller input */
	KMEANS_UNUSED_ERROR,		/*!< not used */
	KMEANS_NO_SEEDS,		/*!< initialization gives 0 seeds */
	KMEANS_NUMBER_ERRORS,		/*!< number of K-means errors */
	KMEANS_EXCEED_ITER_WARNING,	/*!< K-means exceeded max iterations */
	KMEANS_NUMBER_FAULTS		/*!< total number of fault codes */
};

/** 
 * Human-friendly character strings describing each K-means error.
 */
extern const char *KMEANS_ERROR_STRING[];

/* k-means algorithm */
void kmeans(double **a, SIZE_T m, SIZE_T n, double **c, SIZE_T k, SIZE_T *ic1,
	SIZE_T *nc, SIZE_T iter, double *wss, int *ifault); 
void kmeans_loyd(double **x, double **seeds, double **update_seeds,
	SIZE_T *nclass, SIZE_T n, SIZE_T p, SIZE_T K, SIZE_T iter);
void optra(double **a, SIZE_T m, SIZE_T n, double **c, SIZE_T k, SIZE_T *ic1,
        SIZE_T *ic2, SIZE_T *nc, double *an1, double *an2, SIZE_T *live,
        SIZE_T *cd, double *d, SIZE_T *indx);
void qtran(double **a, SIZE_T m, SIZE_T n, double **c, SIZE_T k, SIZE_T *ic1,
        SIZE_T *ic2, SIZE_T *nc, double *an1, double *an2, SIZE_T *live,
        double *d, SIZE_T *indx);

const char *kmeans_error(int err);

#endif /* KMEANS_H */

