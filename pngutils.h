#ifndef _PNGUTILS_H
#define _PNGUTILS_H
#include "array.h"
#include <math.h>
#include <png.h>
#include <pngconf.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

extern int image_width, image_height;
extern png_byte image_color_type;
extern png_byte image_bit_depth;
extern png_bytep *image_row_pointers;

typedef struct vecimg {
  size_t n;
  size_t height; /* height and width only used for ready reference to image*/
  size_t width;
  double **x;
} VecImg;

void read_png_file(char *filename);

void write_png_file(char *filename);

void convert_from_png_to_rgb_matrix(int ***Y, size_t nchannels);

void convert_to_png_from_rgb_matrix(int ***Y, size_t nchannels);

VecImg vectorize_rgb_image(double ***Z, size_t height, size_t width);

void free_img_ptr(void);

#endif /* _PNGUTILS_H */
