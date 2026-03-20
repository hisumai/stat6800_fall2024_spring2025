#ifndef _KUMARASWAMY_H
#define _KUMARASWAMY_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define MAX(a, b) ((a) > (b) ? (a) : (b))
#define MIN(a, b) ((a) < (b) ? (a) : (b))
#define SQ(x) ((x) * (x))

double qKumaraswamy(double p, double a, double b);
double pKumaraswamy(double q, double a, double b);
double dKumaraswamy(double x, double a, double b);
double lKumaraswamy(unsigned int n, double *x, double alpha, double beta);
double neglKumaraswamy(double *pars, double *X, unsigned int n);
double Kumaraswamy_quantile(double q, double a, double b);
double Kumaraswamy_logmoment(double a, double b, int m);

#endif // !_KUMARASWAMY_H
