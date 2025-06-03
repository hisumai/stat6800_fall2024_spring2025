/*
 * Newton-Raphson Algorithm in C; here, first and the second derivatives are required, from Prof. Maitra.
 *
input:
data - some dynamically allocated memory containing data
x0 - the starting point to evaluate
 *f - pointer to the log-likelihood function
 *fprime - pointer to the derivative of the log-likelihood function
 tol - tolerance (convergence criteria)
 xmin - value at which the maximum occurs
 */

// To compile: gcc -c newton_raphson.c -Wall -Wextra -pedantic -std=c17 -lm -O3

#include <math.h>

double newton_raphson(double * data, double x0, double (*f)(double, double *), double (*fprime)(double), double tol, double * xmin) {
    double xnew, ftop, fbot, xold = x0;
    int continue_loop = 0; /* boolean on whether to perform another iteration */
    while (!continue_loop){
        ftop = (*f)(xold, data);
        fbot = (*fprime)(xold);
        xnew = xold - ftop/fbot;
        if(fabs(xnew - xold) < tol) {
            continue_loop = 1; /* solution found, exit loop */
            *xmin = xnew;
            ftop = (*f)(xnew, data);
        }
        else {
            xold = xnew; /* swap for next iteration */
        }
    }
    return ftop;
}
