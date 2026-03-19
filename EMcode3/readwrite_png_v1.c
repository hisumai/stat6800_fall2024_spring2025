
// Code to read a PNG image and save the pixel data in a text file.

/*
// To compile: NEW version
gcc -o readwrite_png readwrite_png.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lpng -lgsl -lgslcblas -O3

// For use with Valgrind or gdb
gcc -o readwrite_png readwrite_png.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lpng -lgsl -lgslcblas -g

valgrind --tool=memcheck --leak-check=yes --show-reachable=yes --num-callers=20  --track-fds=yes --track-origins=yes -v ./readwrite_png -r ./snedecormural_v1.png -n 0

// For use with gcc -fsanitize=flag
gcc -o readwrite_png readwrite_png.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lpng -lgsl -lgslcblas -g -fsanitize=address -fno-omit-frame-pointer

To execute:
./readwrite_png -r ./snedecormural_v1.png -n 1

// To compile: OLD version
gcc -o readwrite_png readwrite_png.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lpng -O3
*/

#include "header_files.h"
#include "constants.h"
#include <png.h>
#include "data_IO.h"


// Cited from https://stackoverflow.com/questions/53185114/how-to-change-rgb-values-from-a-png-image-with-libpng-using-c?rq=3

//int width, height;
//png_byte color_type;
//png_byte bit_depth;
//png_bytep *row_pointers;

/*
   static void process_png(void) {

   / * set wanted color as red * /
   png_byte wanted_color[] = {255,0,0};

   for (unsigned int y = 0; y < height; y++) {
   png_bytep row = row_pointers[y];
   for (unsigned int x = 0; x < width; x++) {
   png_bytep px = &(row[x * 4]);

   / * set pixel to wanted color * /
   for(int i = 0; i < 3; ++i)
   px[i] = wanted_color[i];
   }
   }
   }
   */

double get_pixel_value(double val,int oldMin,int oldMax,int newMin,int newMax){
	return ((((val-oldMin)*(newMax-newMin))/(oldMax-oldMin)) + newMin);
}

void save_pixel_txt_file(int w, int h, int c, int n, char *str, png_bytep* rp, int s){
	if (str && rp){
		char str1[110];//,s[100];
		//strcpy(str1,"");
		//strcat(str1,"data_RGB_");
		if (n && s==1){
			update_filename(str,".png","png_image_normalized_spatial.txt",str1);
		} else if (n){
			update_filename(str,".png","png_image_normalized.txt",str1);
		} else {
			update_filename(str,".png","png_image.txt",str1);
		}
		//strcat(str1,s);
		FILE *fp = fopen(str1,"w");
		if (!fp){
			fprintf(stderr, "Error opening file <%s> for writing.\n",str1);
			return;
		}
		double f = 0;
		//png_bytep row, pixel;
		if (s==1){
			fprintf(fp,"red,green,blue,height,width\n");
		} else {
			fprintf(fp,"red,green,blue\n");
		}
		for (int x = 0; x < w; x++) {
			//for (int y = 0; y < h; y++) {
			//png_bytep* row = rp[y];

			//for (int x = 0; x < w; x++) {
			for (int y = 0; y < h; y++) {
				//png_bytep* pixel = &row[x * c];
				//row = rp[y];
				//pixel = &row[x * c];
				for (int ch = 0; ch < c; ch++) {
					if (n) {
						//f = (get_pixel_value((double)pixel[ch],0,255,0,1)*255+1)/257;
						f = (get_pixel_value((double)rp[y][x*c+ch],0,255,0,1)*255.0+1.0)/257.0;
						if (ch<(c-1)){
							fprintf(fp, "%f,", f);
						} else {
							fprintf(fp, "%f", f);
						}
						//fprintf(fp, "%f,", pixel[ch] / 255.0);  // Fractional [0.0, 1.0]

					} else {
						if (ch<(c-1)){
							fprintf(fp, "%d,",rp[y][x*c+ch] );// pixel[ch]
						} else {
							fprintf(fp, "%d",rp[y][x*c+ch]);// pixel[ch]
						}
						//fprintf(fp, "%d,", pixel[ch]);  // Original integer [0, 255]
					}
					//if (c < channels - 1) fprintf(file, " ");
				}
				if (s==1){
					fprintf(fp, ",%d,%d", y+1,x+1);
				}
				fprintf(fp, "\n");
			}
		}
		if (s==1){
			printf("Saved %dx%d png image with (%d channels) to text file <%s> as %s with (s=%d) spatial co-ordinates (height,width).\n",w, h, c, str1, n ? "fractions (0.0-1.0)" : "integers [0-255]",s);
		} else {
			printf("Saved %dx%d png image with (%d channels) to text file <%s> as %s.\n", 
			       w, h, c, str1, n ? "fractions (0.0-1.0)" : "integers [0-255]");
		}
		//row=NULL;
		//pixel=NULL;
		fclose(fp);	
		}
		return;
		}


		void read_png_func(char *filename, int n, int s) {

			FILE *fp = fopen(filename, "rb");
			//if(!fp) abort();
			if (!fp) {
				fprintf(stderr, "Error opening PNG file.\n");
				return;
			}
			png_structp png = png_create_read_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
			//if(!png) abort();
			if (!png) {
				fprintf(stderr, "Error creating PNG read_struct.\n");
				return;
			}
			png_infop info = png_create_info_struct(png);
			//if(!info) abort();
			if (!info) {
				png_destroy_read_struct(&png, NULL, NULL);
				fclose(fp);
				return;
			}

			if(setjmp(png_jmpbuf(png))){
				//abort();
				png_destroy_read_struct(&png, &info, NULL);
				fclose(fp);
				return;
			}

			png_init_io(png, fp);

			png_read_info(png, info);

			int width      = png_get_image_width(png, info);
			int height     = png_get_image_height(png, info);
			png_byte color_type = png_get_color_type(png, info);
			png_byte bit_depth  = png_get_bit_depth(png, info);
			int channels = png_get_channels(png, info);

			if(bit_depth == 16)
				png_set_strip_16(png);

			if(color_type == PNG_COLOR_TYPE_PALETTE)
				png_set_palette_to_rgb(png);

			if(color_type == PNG_COLOR_TYPE_GRAY && bit_depth < 8)
				png_set_expand_gray_1_2_4_to_8(png);

			if(png_get_valid(png, info, PNG_INFO_tRNS))
				png_set_tRNS_to_alpha(png);

			//if(color_type == PNG_COLOR_TYPE_RGB ||
			//    color_type == PNG_COLOR_TYPE_GRAY ||
			//   color_type == PNG_COLOR_TYPE_PALETTE)
			//  png_set_filler(png, 0xFF, PNG_FILLER_AFTER);

			if(color_type == PNG_COLOR_TYPE_GRAY ||
			   color_type == PNG_COLOR_TYPE_GRAY_ALPHA)
				png_set_gray_to_rgb(png);

			png_read_update_info(png, info);

			png_bytep *row_pointers = (png_bytep*)malloc(sizeof(png_bytep) * height);
			for(int y = 0; y < height; y++) {
				row_pointers[y] = (png_byte*)malloc(png_get_rowbytes(png,info));
			}

			png_read_image(png, row_pointers);

			save_pixel_txt_file(width, height, channels, n, filename, row_pointers, s);

			// Free Memory
			for (int y = 0; y < height; y++){ free(row_pointers[y]);}
			free(row_pointers);
			png_destroy_read_struct(&png, &info, NULL);
			fclose(fp);

			return;
		}

		/*
		   void write_png_file(char *filename) {
		   int y;

		   FILE *fp = fopen(filename, "wb");
		   if(!fp) abort();

		   png_structp png = png_create_write_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
		   if (!png) abort();

		   png_infop info = png_create_info_struct(png);
		   if (!info) abort();

		   if (setjmp(png_jmpbuf(png))) abort();

		   png_init_io(png, fp);

		   png_set_IHDR(
		   png,
		   info,
		   width, height,
		   8,
		   PNG_COLOR_TYPE_RGBA,
		   PNG_INTERLACE_NONE,
		   PNG_COMPRESSION_TYPE_DEFAULT,
		   PNG_FILTER_TYPE_DEFAULT
		   );

		   png_set_expand(png);
		   png_write_info(png, info);
		   png_write_image(png, row_pointers);
		   png_write_end(png, NULL);

		   for(int y = 0; y < height; y++) {
		   free(row_pointers[y]);
		   }
		   free(row_pointers);

		   fclose(fp);
		   }
		   */


		/*
		   void process_png_file() {
		   for(int y = 0; y < height; y++) {
		   png_bytep row = row_pointers[y];
		   for(int x = 0; x < width; x++) {
		   png_bytep px = &(row[x * 4]);
		   }
		   }
		   }
		   */


		int main(int argc, char *argv[]) {
			clock_t begin = clock();
			if(argc <5 || argc>7){
				//abort();
				fprintf(stderr,"Invalid arguments; Correct Argument: <%s> -r <image_file.png> -n <Normalize value 0 (NO) or 1 (YES)> [(Optional) -s <With Spatial Coordinates Yes (1) or No (0)>]\n",argv[0]);
				return EXIT_FAILURE;
			}
			char *read_png_file=NULL;
			int n=-1,s=-1;
			for (int i = 0;i<argc;i++){
				if (strcmp(argv[i], "-r") == 0) {
					if ((i+1)<argc){read_png_file = argv[i + 1];}
				} else if (strcmp(argv[i],"-n")==0){
					if ((i+1)<argc){n = atoi(argv[i+1]);}
				} else if (strcmp(argv[i],"-s")==0){
					if ((i+1)<argc){s = atoi(argv[i+1]);}
				}			
			}

			if ((read_png_file && (n==0 || n==1)) || (s==0 || s==1)){
				read_png_func(read_png_file,n,s);

				//process_png_file();
				//    process_png();
				//	write_png_file(argv[2]);

			} else {
				fprintf(stderr, "Invalid arguments provided.\n");
				return EXIT_FAILURE;
			}
			// Free Memory
			read_png_file=NULL;	
			clock_t end = clock();
			printf("\n \"Reading an input PNG Image\" Program's total Execution Time in seconds = %f\n",(double)(end - begin) / CLOCKS_PER_SEC);
			return EXIT_SUCCESS;
		}



		// Cited from https://stackoverflow.com/questions/65589714/read-and-write-a-png-file-using-libpng-in-c


		//png_infop info_ptr;
		//png_bytepp row_pointers;

		/*
		   void read_png(char *file_name)
		   {
		   FILE *fp = fopen(file_name, "rb");
		   png_structp png_ptr = png_create_read_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
		   png_infop info_ptr = png_create_info_struct(png_ptr);
		   png_init_io(png_ptr, fp);
		   png_read_png(png_ptr, info_ptr, PNG_TRANSFORM_IDENTITY, NULL);
		   row_pointers = png_get_rows(png_ptr, info_ptr);
		   png_destroy_read_struct(&png_ptr, &info_ptr, NULL);
		   fclose(fp);
		   }
		   */

		/*
		   void read_png(char *file_name)
		   {
		   FILE *fp = fopen(file_name, "rb");
		   png_structp png_ptr = png_create_read_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
		   info_ptr = png_create_info_struct(png_ptr);  
		   png_init_io(png_ptr, fp);
		   png_read_png(png_ptr, info_ptr, PNG_TRANSFORM_IDENTITY, NULL);
		   row_pointers = png_get_rows(png_ptr, info_ptr);
		   png_destroy_read_struct(&png_ptr, NULL, NULL); 
		   fclose(fp);
		   }

		   void write_png(char *file_name)
		   {
		   FILE *fp = fopen(file_name, "wb");
		   png_structp png_ptr = png_create_write_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
		   png_init_io(png_ptr, fp);
		   png_set_rows(png_ptr, info_ptr, row_pointers);
		   png_write_png(png_ptr, info_ptr, PNG_TRANSFORM_IDENTITY, NULL);
		   png_destroy_write_struct(&png_ptr, &info_ptr);
		   fclose(fp);
		   }

		   int main(int argc, char *argv[])
		   {
		   read_png(argv[1]);
		   write_png(argv[2]);
		   return 0;
		   }

*/


