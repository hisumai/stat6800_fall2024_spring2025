#include <math.h>
double newton_raphson(double * data, double x0, double (*f)(double, double *), double (*fprime)(double), double tol, double * xmin);
