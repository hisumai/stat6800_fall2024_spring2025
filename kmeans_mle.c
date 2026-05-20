#include "array.h"
#include "findKswamyGaussCopula3DNMM.h"
#include "image_quantization.h"
#include "kmeans++.h"
#include "pngutils.h"
#include <stddef.h>
#include <stdio.h>

/**
 * ??
 *
 * @param v		VecImg {size_t n = height*width, height, width; double
 * **x}
 * @param imkmcq	QuantImg {size_t *class[n], double **means[ncolor,3],
 * size_t *nc[ncolor], double pnsr}
 * @param ncolors	quantization level
 */
double **findMLEGCK3D(VecImg v, QuantImg imkmcq, SIZE_T ncolors) {
  double **pars, ***X;
  SIZE_T *colidx;

  MAKE_MATRIX(pars, ncolors, 9);
  CMAKE_VECTOR(colidx, ncolors);

  CMAKE_3JAGGED1_ARRAY(X, ncolors, 3, imkmcq.nc);

  for (SIZE_T i = 0; i < v.n; i++) {
    for (SIZE_T j = 0; j < 3; j++) {
      /*      printf("\ni=%lu c=%lu j=%lu col=%lu: %f", i,
         imkmcq.class[i], j, colidx[imkmcq.class[i]], v.x[i][j]);
       */
      if (colidx[imkmcq.class[i]] >= imkmcq.nc[imkmcq.class[i]]) {
        printf("[ERROR] about to write past end of array\n");
        exit(0);
      }
      X[imkmcq.class[i]][j][colidx[imkmcq.class[i]]] = v.x[i][j];
    }
    colidx[imkmcq.class[i]]++;
  }

  FREE_VECTOR(colidx);

  for (SIZE_T i = 0; i < ncolors; i++) {
    MLEKswamyGaussCopula3D(X[i], imkmcq.nc[i], pars[i]);
  }
  FREE_3ARRAY(X);

  return pars;
}
