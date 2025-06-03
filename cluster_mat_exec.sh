
#!/bin/bash

# Check if the script is already executable
#echo "$0"
if [ ! -x "$0" ]; then
    echo "Making the script executable..."
    chmod +x "$0"

  # Optionally, re-execute the script now that it is executable
  exec "$0" "$@"
fi



gcc -c data_IO.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
gcc -o cluster_mat cluster_mat.c data_IO.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
