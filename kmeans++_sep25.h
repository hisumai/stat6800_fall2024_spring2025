#ifndef _KMEANS_PP_H
#define _KMEANS_PP_H

#include <float.h>
#include <string.h>

#include "kmeans_sep25.h"
#include "util_sep25.h"
#include "constants_sep25.h"

#define SIZE_T size_t


int kmeans_init_av07(SIZE_T n, SIZE_T p, double **X, SIZE_T k, double **seeds, size_t greedy);
void kmeans_plusplus_best(double **x, size_t n, size_t p, size_t k, size_t greedy,
			  double **centers, size_t numbest, size_t no_change);

#endif /*_KMEANS_PP_H*/

