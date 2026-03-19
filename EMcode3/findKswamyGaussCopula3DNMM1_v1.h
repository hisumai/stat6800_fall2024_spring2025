#ifndef _FINDKSWAMYGAUSSCOPULA3D_H
#define _FINDKSWAMYGAUSSCOPULA3D_H

#include "Kumaraswamy_sep25.h"
#include "array_sep25.h"
#include "as241_sep25.h"
#include "image_quantization.h"
#include "nelder_mead_min_sep25.h"
#include "util_sep25.h"

typedef struct real1Ddata {
  int n;
  double *X;
} Real1DData;

typedef struct real3Ddata {
  int n;
  double **X;
} Real3DData;

double detcorr3mat(double rho12, double rho13, double rho23);

void invcorr3matminusI(double *pinvmat, double rho12, double rho13,
                       double rho23, double detcorr);

double llhd3DKumaraswamyGaussiancopulas(double alphas[], double betas[],
                                        double rhos[], double **X,
                                        unsigned int n);

double negllhdKumaraswamy(int p, double *theta, void *ext);

double negllhdKswamyGaussCopula3D(int p, double *theta, void *ext);

void MLEKumaraswamy1D(double *X, unsigned int n, double init[]);

void initMLEKswamyGaussCopula3D(double **X, unsigned int n, double init[],
                                unsigned int method);

void MLEKswamyGaussCopula3D(double **X, unsigned int n, double init[]);

double **findMLEGCK3D(VecImg v, QuantImg imkmcq, SIZE_T ncolors);

void MLEKswamyGaussCopula3D_v1(double **X, unsigned int n, double init[], double res[]);

#endif /*_FINDKSWAMYGAUSSCOPULA3D_H */
