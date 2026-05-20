#include "image_quantization.h"
#include "constants.h"

/*
// not needed any more.
double range(double *x, size_t n) {
        double minmax[2] = {INFINITY, -INFINITY};
        for (SIZE_T i = 0; i < n; i++) {
                if (x[i] < minmax[0])
                        minmax[0] = x[i];
                else
                        if (x[i] > minmax[1])
                                minmax[1] = x[i];
        }
        return minmax[1] - minmax[0];
}
*/

QuantImg kmeans_quantized_image(VecImg v, SIZE_T ncolors, SIZE_T niter,
                                SIZE_T no_change_iter, short scaled,
                                double ranges[]) {
  QuantImg im;
  int ifault;
  double *w, wss = 0, **x, ra[3] = {1, 1, 1};
  SIZE_T i, j;

  MAKE_VECTOR(im.class, v.n);	/* image_height * image_width */
  MAKE_MATRIX(im.means, ncolors, 3);

  if (scaled) {
    for (i = 0; i < 3; i++)
      ra[i] = ranges[i];
  }

  MAKE_MATRIX(x, v.n, 3);

  for (i = 0; i < v.n; i++)
    for (j = 0; j < 3; j++)
      x[i][j] = v.x[i][j] / ra[j];

  kmeans_plusplus_best(x, v.n, 3, ncolors, 0, im.means, niter, no_change_iter);

  MAKE_VECTOR(im.nc, ncolors);
  MAKE_VECTOR(w, ncolors);

  kmeans(x, v.n, 3, im.means, ncolors, im.class, im.nc, 1000, w, &ifault);

  for (i = 0; i < ncolors; i++)
    for (j = 0; j < 3; j++)
      im.means[i][j] *= ra[j];

  for (i = 0; i < ncolors; i++)
    wss += w[i]; /* this only holds for unscaled examples */

  im.psnr = -10 * log10(wss / v.n);

  FREE_MATRIX(x);

  FREE_VECTOR(w);

  return im;
}
