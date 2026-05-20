#include "Kumaraswamy.h"
#include "array.h"
#include "findKswamyGaussCopula3DNMM.h"
#include "image_quantization.h"
#include "kmeans++.h"
#include "pngutils.h"
#include <stddef.h>
// #include <sys/resource.h>
#include "data_IO.h"
#include "em1.h"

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

	int ***Y, ***T, ***T1;
	double ***Z;

	read_png_file(argv[1]);

	MAKE_3ARRAY(Y, (size_t)image_height, (size_t)image_width, nchannels);
	MAKE_3ARRAY(T, (size_t)image_height, (size_t)image_width, nchannels);
	MAKE_3ARRAY(Z, (size_t)image_height, (size_t)image_width, nchannels);
	MAKE_3ARRAY(T1, (size_t)image_height, (size_t)image_width, nchannels);
	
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

	//for (int i = 0;i<(image_height*image_width);i++)
	//	printf("%zu ",image.class[i]);
	//printf("\n");
	
	size_t *comp;
	MAKE_VECTOR(comp,k);
	size_t sum;
	for (int i = 0;i<(int)k;i++){
		sum=0;
		for (int j = 0;j<(image_height*image_width);j++)
			if (image.class[j]==(size_t)i) sum++;
		comp[i] = sum;
	}
	
	double *pi;
	MAKE_VECTOR(pi,k);
	for (int i = 0;i<(int)k;i++)
		pi[i]=(double)comp[i]/(image_width*image_height);
	
	//printf("%d %d %d\n",image_width,image_height,image_width*image_height);
	
	//for (int i = 0;i<(int)k;i++)
	//	printf("%zu ",comp[i]);
	//printf("\n");
	
	printf("Component probabilities from K-means clustering to initialize \\pi_g for EM:\n");
	for (int i = 0;i<(int)k;i++)
		printf("%f ",pi[i]);
	printf("\n");
	
	
	
	//printf("VecImage\n");
	//printf("%zu %zu %zu %zu %zu\n",v.n,v.height,v.width, sizeof v.x, sizeof v.x[0]);
	
	/*for (int i = 0; i <(int) v.n; i++){
    for (int j = 0; j < 3; j++)
      printf("%f ",v.x[i][j]);
	printf("\n");
	}
	
	for (int i = 0; i < image_width; i++)
		for (int j = 0; j < image_height; j++){
			for (size_t k = 0; k < nchannels; k++)
				printf("%f ",Z[i][j][k]);
			printf("\n");
		}*/
	
	/*int kk = 0, idx=0;
	for (int i = 0; i < image_height; i++){
		for (int j = 0; j < image_width; j++){
			idx = i*image_width+j;
			for (int kc = 0; kc < (int)nchannels; kc++){
				if (v.x[idx][kc]==Z[i][j][kc])
					kk++;
			}
		}
	}*/
	
	//printf("kk= %d, v.n=%zu, v.nxnchannels=%zu\n",kk,v.n,v.n*nchannels);		
	//if (kk==(int)v.n) printf("v==Z %d\n",(kk==(int)v.n));			
	
	/*
	int ***Y1;
	double ***Z1;
	MAKE_3ARRAY(Y1, (size_t)image_width, (size_t)image_height, nchannels);
	MAKE_3ARRAY(Z1, (size_t)image_width, (size_t)image_height, nchannels);

	convert_from_png_to_rgb_matrix(Y1, nchannels);

	for (int i = 0; i < image_width; i++){
		for (int j = 0; j < image_height; j++){
			for (size_t k = 0; k < nchannels; k++){
				Z1[i][j][k] = (Y1[i][j][k] + 1.) / 257.0;
				printf("%f ",Z1[i][j][k]);
			}
			printf("\n");
		}
	}
	
	FILE *fp = fopen("data1.out","w");
	
	for (int i = 0; i < image_width; i++)
		for (int j = 0; j < image_height; j++){
			for (size_t k = 0; k < nchannels; k++)
				fprintf(fp,"%f ",Z1[i][j][k]);
			fprintf(fp,"\n");
		}
	fclose(fp);
	
	FREE_3ARRAY(Z1);
	FREE_3ARRAY(Y1);
	*/
	
	
	/*FILE *fp = fopen("data.out","w");
	
	for (int i = 0; i < image_height; i++)
		for (int j = 0; j < image_width; j++){
			for (size_t k = 0; k < nchannels; k++)
				fprintf(fp,"%f ",Z[i][j][k]);
			fprintf(fp,"\n");
		}
	fclose(fp);*/
	
	/*fp = fopen("data1.out","w");
	
	for (int i = 0; i <(int) v.n; i++){
		for (int j = 0; j < 3; j++)
			fprintf(fp,"%f ",v.x[i][j]);
		fprintf(fp,"\n");
	}
	fclose(fp);*/
	
	
	double **pmat, **tdata;
	MAKE_MATRIX(pmat, v.n,k);
	MAKE_MATRIX(tdata,nchannels,v.n);
	
	// Storing transposed data in tdata (3xn) from v (vectorized rgb image) having (v.n x 3).
	for (int i = 0; i <(int) v.n; i++)
		for (int j = 0; j < 3; j++)
			tdata[j][i]=v.x[i][j];
	
	
	
	
	// Storing transposed data in tdata (3xn) from 3d array Z[height][width][nchannels].	
	/* int idx=0;
	for (int i = 0; i < image_height; i++){
		for (int j = 0; j < image_width; j++){
			idx = i*image_width+j;
			for (int kc = 0; kc < (int)nchannels; kc++){
				tdata[kc][idx]=Z[i][j][kc];
			}
		}
	}*/
	
	for (int i = 0;i<(int) v.n;i++){
		memset(pmat[i],0,(size_t)k * sizeof(double)); /* Initialize pmat matrix */
	}
	
	int *ind;
	MAKE_VECTOR(ind, v.n);	
	double **em_medians;
	MAKE_MATRIX(em_medians, k, nchannels);	
	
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
		
		int nk=(int)k, nch = (int)(nchannels*3);
		printf("**** Final K-means MLE parameter estimates to initialize EM. ****\n");
		printMatrix(pars,&nk,nk,&nch,0);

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
		
		strcpy(str2,"");
		update_filename(argv[1],".png","kmeans_pi_k_",str2);
		strcat(str2,str1);
		strcat(str2,".out");
		
		fp = fopen(str2,"w");
		if (fp==NULL){
			fprintf(stderr, "Error opening %s file:\n",str2);
		} else {
			for (int i = 0;i<(int)k;i++)
				fprintf(fp,"%f ",pi[i]);
			fprintf(fp,"\n");
			fclose(fp);
			printf("Done saving k-means pi_g to file=%s\n",str2);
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
		printf("Quantized Image from K-means MLE saved in file = %s\n",str);
		
		
		strcpy(str2,"");
		update_filename(argv[1],".png","k_",str2);
		strcat(str2,str1);
		strcat(str2,".out");
		
		
		//EM(v.x, (int)v.n, (int)nchannels, pars, (int)k,9,pi,(int)k,pmat, str2);// Incorrect dimensions
		//EM(v.x, (int)nchannels,(int)v.n, pars, (int)k,9,pi,(int)k,pmat, str2);// comp-density NAN; M-step segfault
		//EM(tdata, (int)nchannels, (int)v.n, pars, (int)k,9,pi,(int)k,pmat, str2);// M-step segfault error.//tdata obtained from Z.
		
		EM(tdata, (int)nchannels, (int)v.n, pars, (int)k,9,pi,(int)k,pmat, str2, ind);//tdata obtained from v;
		
		//int ctr=0;
		//for (int i = 0;i<(int)v.n;i++)
		//	if (ind[i]>=0 && ind[i]<(int)k) ctr++;
		//printf("Valid Indexes = %d\n",ctr);
		
		for (SIZE_T i = 0; i < k; i++)
			for (SIZE_T j = 0; j < nchannels; j++)
				em_medians[i][j] =
					Kumaraswamy_quantile(0.5, pars[i][2 * j], pars[i][2 * j + 1]);
		
		nch = (int)nchannels;
		printf("Median results based on EM:\n");
		printMatrix(em_medians,&nk,nk,&nch,0);
		
		l = 0;
		for (int i = 0; i < image_height; i++)
			for (int j = 0; j < image_width; j++) {
				if (l<v.n){
				for (size_t k = 0; k < nchannels; k++)
					T1[i][j][k] = MIN(round(257 * em_medians[ind[l]][k]) - 1, 255);
				l++;
				}
			}
		
		//printf("%d %d\n",T1[0][0][0],T1[0][0][1]);
		
		/*ctr=0;
		for (int i = 0; i < image_height; i++)
			for (int j = 0; j < image_width; j++)
				for (size_t k = 0; k < nchannels; k++)
					if (T1[i][j][k]>=0 && T1[i][j][k]<=255) ctr++;*/
				
		//printf("Height= %d,Width=%d,Channels=%zu,HxWxC=%zu,v.n=%zu, Valid pixels=%d\n",image_height,image_width,nchannels,image_height*image_width*nchannels,v.n,ctr);
		
		strcpy(str,"");
		update_filename(argv[1],".png","em_k_",str);
		strcat(str,str1);
		strcat(str,".png");
		
		convert_to_png_from_rgb_matrix(T1, nchannels);

		write_png_file(str);
		printf("Quantized Image from EM saved in file = %s\n",str);
		
	}

	FREE_VECTOR(v.x);
	FREE_VECTOR(image.nc);
	FREE_VECTOR(image.class);
	FREE_MATRIX(image.means);
	
	FREE_VECTOR(ind);
	FREE_MATRIX(em_medians);
	FREE_VECTOR(pi);
	FREE_VECTOR(comp);
	FREE_MATRIX(pmat);
	FREE_MATRIX(tdata);
	FREE_MATRIX(pars);
	
	FREE_3ARRAY(T1);
	FREE_3ARRAY(T);
	FREE_3ARRAY(Z);
	free_img_ptr();

	return EXIT_SUCCESS;
}
