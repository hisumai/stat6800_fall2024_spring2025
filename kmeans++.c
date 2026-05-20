/**
 * @file kmeans++.c
 * @author Ranjan Maitra, maitra@iastate.edu
 * @date Last updated
 *   in $Revision: 4690 $
 *   on $Date: 2016-07-24 15:35:46 -0500 (Tue, 15 Mar 2016) $
 *   by $Author: kdorman $
 *
 * Pick seeds according to k-means++ by Arthur and Vassilvitskii (2007) (AV07).
 * This method chooses the first seed at random.  Then, all subsequent seeds
 * are chosen in proportion to their minimum distance to all preceding seeds.
 */

#include "kmeans++.h"

enum {
  INITIALIZATION_NO_ERROR,                /*!< error-free condition */
  INITIALIZATION_UNDERFLOW_ERROR,         /*!< underflow error */
  INITIALIZATION_SINGULAR_MATRIX_ERROR,   /*!< singular matrix error */
  INITIALIZATION_INSUFFICIENT_DATA_ERROR, /*!< insufficient error */
  INITIALIZATION_INVALID_SETUP_ERROR,     /*!< invalid setup */
  INITIALIZATION_MEMORY_ALLOCATION_ERROR, /*!< memory allocation failed */
  INITIALIZATION_EIGENDECOMP_ERROR,       /*!< trouble with eigen decompos
ition */
  INITIALIZATION_KMEANS_ERROR,            /*!< error in call to K-means */
  INITIALIZATION_NO_SEEDS,                /*!< failure to produce any seed
s */
  INITIALIZATION_INTERNAL_ERROR,          /*!< internal error */
  INITIALIZATION_NUMBER_OF_STATUSES       /*!< total number of fault codes
                                           */
};

/**
 * Implement initialization method of Arthur and Vassilvitskii (2007) (AV07).
 *
 * @param n number of observations (rows of matrix)
 * @param p number of observations (columns of matrix)
 * @param X data matrix
 * @param k number of clusters
 * @param seeds the centers chosen at the initialization phase of kmeans++
 * @return error status
 */
int kmeans_init_av07(SIZE_T n, SIZE_T p, double **X, SIZE_T k, double **seeds,
                     size_t greedy) {
  double d, r;
  SIZE_T i, j, l, m, s = 0;
  SIZE_T log_k = MAX(1, log(k));
  double dmin;
  double dsum = 0;  /* sum of minimum sq. distances to seed set */
  double *W = NULL; /* min. squared distances to seed set */

  if (!greedy)
    log_k = 1;

  MAKE_VECTOR(W, n);

  if (!W)
    return INITIALIZATION_MEMORY_ALLOCATION_ERROR;

  for (j = 0; j < k; j++) {
    /* choose the first seed at random from the data */
    if (j == 0) {
      dmin = INFINITY;
      m = 0;
      do {
        i = n * STD_UNIF; /* TODO: allows multiple selections of same seed */
        dsum = 0;
        for (l = 0; l < n; l++) {
          W[l] = sqdist(X[l], X[i], p);
          dsum += W[l];
        }
        if (dsum < dmin) {
          dmin = dsum;
          s = i;
        } else
          s = i;
        m++;
      } while (m < log_k);

      memcpy(seeds[0], X[s], p * sizeof **seeds);
      dsum = dmin;
    } else {
      /* W/sum W is the cdf for choosing next seed */
      dmin = INFINITY;
      m = 0;
      do {
        r = dsum * STD_UNIF;
        for (i = 0, dsum = 0; (i < n) && (dsum < r); dsum += W[i++])
          ;
        i--;
        if (greedy) {
          dsum = 0; /* wss */
          for (l = 0; l < n; l++) {
            d = sqdist(X[l], X[i], p);
            if (d < W[l])
              dsum += d;
            else
              dsum += W[l];
          }
          if (dsum < dmin) {
            dmin = dsum;
            s = i;
          }
        } else
          s = i;
        m++;
      } while (m < log_k);

      memcpy(seeds[j], X[s], p * sizeof **seeds);

      /* reset minimum distance, maybe */
      dsum = 0;
      for (i = 0; i < n; i++) {
        d = sqdist(X[i], seeds[j], p);
        if (d < W[i])
          W[i] = d;
        dsum += W[i];
      }
    }
  }

  FREE_VECTOR(W);
  return INITIALIZATION_NO_ERROR;
} /* kmeans_init_av07 */

/**
 * Run kmeans++ for numbest times. This function repeats kmeans++ numbest times
 * and returns the solution (and kmeans solution) that produced the minimum
 * WSS.
 *
 * TODO: This function does not follow convention of 0 return for success,
 * for that see #kmeanspp_timed().
 *
 * @param x data matrix of n rows and p columns
 * @param n number of observations
 * @param p number of coordinates
 * @param k number of classes/groups
 * @param greedy if greedy method is to be used
 * @param centers returned centers
 */
void kmeans_plusplus_best(double **x, size_t n, size_t p, size_t k,
                          size_t greedy, double **centers, size_t numbest,
                          size_t no_change) {
  double **means, w = INFINITY;
  size_t ii, i, j, *iclass, *nclass, nch_iter = 0;
  int ifault = 0;
  double *wss, sum;

  MAKE_VECTOR(wss, k);
  MAKE_VECTOR(nclass, k);
  MAKE_VECTOR(iclass, n);
  MAKE_MATRIX(means, k, p);

  for (ii = 0; (ii < numbest) && (nch_iter < no_change); ii++) {
    do {
      if (ifault != KMEANS_EXCEED_ITER_WARNING)
        kmeans_init_av07(n, p, x, k, means, greedy);
      kmeans(x, n, p, means, k, iclass, nclass, 1000, wss, &ifault);
    } while (ifault != KMEANS_NO_ERROR);
    /*    printf("Done identifying centers %zu no change for last %zu
       iterations\n", ii, nch_iter); */
    sum = 0;
    for (i = 0; i < k; i++)
      sum += wss[i];

    if (sum < w) {
      w = sum;
      for (i = 0; i < k; i++) {
        for (j = 0; j < p; j++) {
          centers[i][j] = means[i][j];
        }
        nch_iter = 0;
      }
    } else
      nch_iter++;
    /*		printf("Done with current WSS = %f current lowest WSS = %f\n",
     * sum, w);*/
  }
  FREE_VECTOR(wss);
  FREE_VECTOR(iclass);
  FREE_VECTOR(nclass);
  FREE_MATRIX(means);
  return;
}
