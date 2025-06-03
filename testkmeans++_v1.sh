#!/bin/bash

gcc -c kmeans++.c -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -O3
gcc -c kmeans.c -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -O3
gcc -c util.c -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas  -O3
gcc -o testkmeans++_v1 testkmeans++_v1.c data_IO.o kmeans.o kmeans++.o util.o -Wall -Wextra -pedantic -std=c17 -lm -lRmath -lgsl -lgslcblas -O3
