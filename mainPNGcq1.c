#include "Kumaraswamy.h"
#include "array.h"
#include "findKswamyGaussCopula3DNMM.h"
#include "image_quantization.h"
#include "kmeans++.h"
#include "pngutils.h"
#include <stddef.h>
// #include <sys/resource.h>
#include "data_IO.h"

int image_width, image_height;
png_byte image_color_type;
png_byte image_bit_depth;
png_bytep *image_row_pointers;

int main(int argc, char *argv[]) {
	VecImg v;
	QuantImg image;
	double ra[] = {1, 1, 1}, **pars, **mlemedians;
	SIZE_T k, niter = 1000, no_change_iter = 100, l = 0, nchannels = 3,
	       jj = 0; //k = 16, k = 8

	/*
	   struct rlimit rl;
	   getrlimit(RLIMIT_STACK, &rl);
	   printf("Stack size limit: %lu bytes\n", rl.rlim_cur);
	   */

	if (argc != 3){
		fprintf(stderr,"3 arguments required: %s <Input png file> <Number of components >= 0>\n",argv[0]);
		abort();
	}

	sscanf(argv[2],"%zu",&k);
	if ((int)k<=0) abort();
	printf("Number of components = %zu\n",k);

	char str[100], str1[20];



	int ***Y, ***T;
	double ***Z;

	read_png_file(argv[1]);

	MAKE_3ARRAY(Y, (size_t)image_height, (size_t)image_width, nchannels);
	MAKE_3ARRAY(T, (size_t)image_height, (size_t)image_width, nchannels);
	MAKE_3ARRAY(Z, (size_t)image_height, (size_t)image_width, nchannels);

	convert_from_png_to_rgb_matrix(Y, nchannels);

	for (int i = 0; i < image_height; i++)
		for (int j = 0; j < image_width; j++)
			for (size_t k = 0; k < nchannels; k++)
				Z[i][j][k] = (Y[i][j][k] + 1.) / 257.0;

	FREE_3ARRAY(Y);

	v = vectorize_rgb_image(Z, (size_t)image_height, (size_t)image_width);

	image = kmeans_quantized_image(v, k, niter, no_change_iter, 0, ra);

	update_filename(argv[1],".png","result_k_",str);
	snprintf(str1,sizeof(str1),"%zu",k);
	strcat(str,str1);
	strcat(str,".png");



	if (jj) { /* want to print out kmeans_quantized_image*/
		for (int i = 0; i < image_height; i++)
			for (int j = 0; j < image_width; j++) {
				for (size_t k = 0; k < nchannels; k++)
					T[i][j][k] =
						MIN(round(257 * image.means[image.class[l]][k]) - 1, 255);
				l++;
			}

		convert_to_png_from_rgb_matrix(T, nchannels);

		//write_png_file(argv[2]);
		write_png_file(str);
	}

	else {

		printf("Done with k-means\n");

		/*  printf("%d %f ", Y[0][0][0], Z[0][0][0]);*/

		pars = findMLEGCK3D(v, image, k);

		printf("Done with computing the MLEs\n");

		char str2[100];
		update_filename(argv[1],".png","kmeans_mle_pars_k_",str2);
		strcat(str2,str1);
		strcat(str2,".out");
		FILE *fp = fopen(str2,"w");
		if (fp==NULL){
			fprintf(stderr, "Error opening %s file:\n",str2);
			//return;
		} else {
			for (int i = 0;i<(int)k;i++){
				for (int j = 0;j<9;j++){
					fprintf(fp,"%f ",pars[i][j]);
				}
				fprintf(fp,"\n");
			}
			fclose(fp);
			printf("Done saving k-means MLE pars to file=%s\n",str2);
		}

		MAKE_MATRIX(mlemedians, k, nchannels);

		for (SIZE_T i = 0; i < k; i++)
			for (SIZE_T j = 0; j < nchannels; j++)
				mlemedians[i][j] =
					Kumaraswamy_quantile(0.5, pars[i][2 * j], pars[i][2 * j + 1]);

		l = 0;
		for (int i = 0; i < image_height; i++)
			for (int j = 0; j < image_width; j++) {
				for (size_t k = 0; k < nchannels; k++)
					T[i][j][k] = MIN(round(257 * mlemedians[image.class[l]][k]) - 1, 255);
				l++;
			}

		FREE_MATRIX(mlemedians);

		convert_to_png_from_rgb_matrix(T, nchannels);

		//write_png_file(argv[2]);
		write_png_file(str);
	}

	FREE_VECTOR(v.x);
	FREE_VECTOR(image.nc);
	FREE_VECTOR(image.class);
	FREE_MATRIX(image.means);

	FREE_3ARRAY(T);
	FREE_3ARRAY(Z);

	return EXIT_SUCCESS;
}
