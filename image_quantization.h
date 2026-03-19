#ifndef _IMAGE_QUANTIZATION_H
#define _IMAGE_QUANTIZATION_H

#include "kmeans++_sep25.h"

#include "pngutils.h"

/* double range(double *x, size_t n); */

typedef struct quantimg {
  size_t *class;
  double **means;
  size_t *nc;
  double psnr;
} QuantImg;

QuantImg kmeans_quantized_image(VecImg v, SIZE_T ncolors, SIZE_T niter,
                                SIZE_T no_change_iter, short scale,
                                double ranges[]);

#endif /* _IMAGE_QUANTIZATION_H */
