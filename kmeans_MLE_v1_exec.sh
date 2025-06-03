
#!/bin/bash

# Check if the script is already executable
echo "$0"
if [ ! -x "$0" ]; then
    echo "Making the script executable..."
    chmod +x "$0"

  # Optionally, re-execute the script now that it is executable
  exec "$0" "$@"
fi



gcc -c data_IO.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
gcc -c compute.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
gcc -o marginal.o -c marginal_v1.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
gcc -o MLE_new.o -c MLE_new_v1.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
gcc -c nelder_mead_min.c -Wall -Wextra -pedantic -std=c17 -lm -O3
gcc -o kmeans_MLE_v1 kmeans_MLE_v1.c data_IO.o compute.o nelder_mead_min.o MLE_new.o marginal.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
