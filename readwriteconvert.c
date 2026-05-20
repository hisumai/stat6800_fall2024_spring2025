#include "array.h"
#include "pngutils.h"
#include <math.h>
#include <stddef.h>

void read_png_file(char *filename) {
  FILE *fp = fopen(filename, "rb");
  if (!fp)
    abort();
  png_structp png =
      png_create_read_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
  if (!png)
    abort();
  png_infop info = png_create_info_struct(png);
  if (!info)
    abort();
  if (setjmp(png_jmpbuf(png)))
    abort();
  png_init_io(png, fp);
  png_read_info(png, info);
  image_width = png_get_image_width(png, info);
  image_height = png_get_image_height(png, info);
  image_color_type = png_get_color_type(png, info);
  image_bit_depth = png_get_bit_depth(png, info);

  if (image_bit_depth == 16)
    png_set_strip_16(png);

  if (image_color_type == PNG_COLOR_TYPE_PALETTE)
    png_set_palette_to_rgb(png);

  if (image_color_type == PNG_COLOR_TYPE_GRAY && image_bit_depth < 8)
    png_set_expand_gray_1_2_4_to_8(png);

  if (png_get_valid(png, info, PNG_INFO_tRNS))
    png_set_tRNS_to_alpha(png);

  if (image_color_type == PNG_COLOR_TYPE_RGB ||
      image_color_type == PNG_COLOR_TYPE_GRAY ||
      image_color_type == PNG_COLOR_TYPE_PALETTE)
    png_set_filler(png, 0xFF, PNG_FILLER_AFTER);

  if (image_color_type == PNG_COLOR_TYPE_GRAY ||
      image_color_type == PNG_COLOR_TYPE_GRAY_ALPHA)
    png_set_gray_to_rgb(png);

  png_read_update_info(png, info);

  image_row_pointers = (png_bytep *)malloc(sizeof(png_bytep) * image_height);
  for (int y = 0; y < image_height; y++) {
    image_row_pointers[y] = (png_byte *)malloc(png_get_rowbytes(png, info));
  }

  png_read_image(png, image_row_pointers);

  png_destroy_read_struct(&png, &info, NULL);

  fclose(fp);
}

void write_png_file(char *filename) {

  FILE *fp = fopen(filename, "wb");
  if (!fp)
    abort();

  png_structp png =
      png_create_write_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
  if (!png)
    abort();

  png_infop info = png_create_info_struct(png);
  if (!info)
    abort();

  if (setjmp(png_jmpbuf(png)))
    abort();

  png_init_io(png, fp);

  png_set_IHDR(png, info, image_width, image_height, 8, PNG_COLOR_TYPE_RGBA,
               PNG_INTERLACE_NONE, PNG_COMPRESSION_TYPE_DEFAULT,
               PNG_FILTER_TYPE_DEFAULT);

  png_set_expand(png);
  png_write_info(png, info);
  png_write_image(png, image_row_pointers);
  png_write_end(png, NULL);

  //for (int y = 0; y < image_height; y++) {
   // free(image_row_pointers[y]);
  //}
  //free(image_row_pointers);
  
  png_destroy_write_struct(&png, &info);

  fclose(fp);
}

void convert_from_png_to_rgb_matrix(int ***Y, size_t nchannels) {

  /* reads in as integer values and stores as 3D array (matrix of RGBs)*/

  for (int y = 0; y < image_height; y++) {
  //for (int y = 0; y < image_width; y++) {  
    png_bytep row = image_row_pointers[y];
    for (int x = 0; x < image_width; x++) {
	//for (int x = 0; x < image_height; x++) {	
      png_bytep px = &(row[x * 4]);

      /* read and store pixel value*/
      for (size_t i = 0; i < nchannels; ++i)
        Y[y][x][i] = (int)px[i];
    }
  }

  //printf(" %d ", Y[0][0][0]);
}

void convert_to_png_from_rgb_matrix(int ***Y, size_t nchannels) {

  /* converts to trivariate vector (ignoring alpha) */

  for (int y = 0; y < image_height; y++) {
    png_bytep row = image_row_pointers[y];
    for (int x = 0; x < image_width; x++) {
      png_bytep px = &(row[x * 4]);

      /* set pixel to Y's color*/
      for (size_t i = 0; i < nchannels; ++i)
        px[i] = (png_byte)Y[y][x][i];
    }
  }
}

VecImg vectorize_rgb_image(double ***Z, size_t height, size_t width) {
  VecImg v;
  size_t k = 0;

  v.n = height * width;
  v.height = height;
  v.width = width;

  MAKE_VECTOR(v.x, v.n);

  for (size_t i = 0; i < height; i++)
    for (size_t j = 0; j < width; j++)
      v.x[k++] = Z[i][j];

  return v;
}

void free_img_ptr(void){
	if (!image_row_pointers)
		return;
	for (int y = 0; y < image_height; y++) {
		free(image_row_pointers[y]);
		}
	free(image_row_pointers);
	image_row_pointers=NULL;
	return;
}
	
