
#!/bin/bash

# Check if the script is already executable
#echo "$0"
if [ ! -x "$0" ]; then
    echo "Making the script executable..."
    chmod +x "$0"

  # Optionally, re-execute the script now that it is executable
  exec "$0" "$@"
fi



#gcc -c data_IO.c -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
gcc -c nelder_mead_min_v2.c -Wall -Wextra -pedantic -std=c17 -lm -O3
gcc -o EM_algo_v1 EM_algo_v1.c nelder_mead_min_v2.o -Wall -Wextra -pedantic -std=c17 -lm -lgsl -lgslcblas -O3
