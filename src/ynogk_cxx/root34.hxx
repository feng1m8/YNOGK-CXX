#ifndef ROOT34_H
#define ROOT34_H

#include <cmath>
#include <complex>

#include "ConstantsUnits.h"

extern "C"
{
    void sort(double a1, double a2, double a3, double *s);
    int root3(double b, double c, double d, std::complex<double> *roots, unsigned int *del);
    int root4(double b, double c, double d, double e,
              std::complex<double> *r4, unsigned int *reals);
}

#endif
