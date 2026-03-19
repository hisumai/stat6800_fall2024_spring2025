#include "Kumaraswamy_sep25.h"
#include <math.h>

double qKumaraswamy(double p, double a, double b) {
  if ((p < 0) || (p > 1)) {
    printf("p=%f has to be in [0,1] in qKumaraswamy: returning -1\n", p);
    return -1;
  } else {
    return 1 - (1 - pow(pow(1 - p, 1 / b), 1 / a));
  }
}

double pKumaraswamy(double q, double a, double b) {
  return 1 - pow(1 - pow(MIN(MAX(q, 0), 1), a), b);
}

double dKumaraswamy(double x, double a, double b) {
  return a * b * pow(MIN(MAX(x, 0), 1), a - 1) *
         pow(1 - pow(MIN(MAX(x, 0), 1), a), (b - 1));
}

double lKumaraswamy(unsigned int n, double *x, double alpha, double beta) {
  double sumlogx = 0, sumlog1minusx = 0;

  for (unsigned int i = 0; i < n; i++) {
    sumlog1minusx += log(1 - pow(x[i], alpha));
    sumlogx += log(x[i]);
  }

  return n * (log(alpha) + log(beta)) + (alpha - 1) * sumlogx +
         (beta - 1) * sumlog1minusx;
}

double neglKumaraswamy(double *pars, double *X, unsigned int n) {
  if ((pars[0] <= 0) | (pars[1] <= 0)) {
    return 1 / 0.;
  } else {
    return -lKumaraswamy(n, X, pars[0], pars[1]);
  }
}

double Kumaraswamy_quantile(double q, double a, double b) {
  if (MIN(a, b) <= 0)
    return INFINITY;
  else
    return pow(1 - pow(1 - q, 1 / b), 1 / a);
}

double Kumaraswamy_logmoment(double a, double b, int m) {
  return log(b) + lgamma(1 + m / a) + lgamma(b) - lgamma(1 + b + m / a);
}
