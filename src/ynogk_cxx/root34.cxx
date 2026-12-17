#include <algorithm>
#include <complex>
#include <cstring>
#include <functional>
#include <iterator>

extern "C"
{
#include "solve2345.h"
}

extern "C" void sort(double a1, double a2, double a3, double *s)
{
    s[0] = a1;
    s[1] = a2;
    s[2] = a3;

    std::sort(s, s + 3, std::greater<double>());
}

extern "C" int root3(double b, double c, double d, std::complex<double> *roots, unsigned int *reals)
{
    double zeror[3], zeroi[3];

    if (b == 0.0)
        cubicSolveDepressed(c, d, zeror, zeroi);
    else
        cubicSolveMonic(b, c, d, zeror, zeroi);

    if (zeroi[0] == 0.0)
    {
        std::sort(std::begin(zeror), std::end(zeror), std::greater<double>());
        roots[1] = zeror[0];
        roots[2] = zeror[1];
        roots[3] = zeror[2];

        *reals = 3;
    }
    else
    {
        roots[1] = {zeror[2], zeroi[2]};
        roots[2] = {zeror[0], zeroi[0]};
        roots[3] = {zeror[1], zeroi[1]};

        *reals = 1;
    }

    return 0;
}

extern "C" int root4(double b, double c, double d, double e, std::complex<double> *roots, unsigned int *reals)
{
    double zeror[4], zeroi[4];

    if (b == 0.0)
        quarticSolveDepressed(c, d, e, zeror, zeroi);
    else
        quarticSolveMonic(b, c, d, e, zeror, zeroi);

    *reals = 0;
    for (int i = 0; i < 4; ++i)
    {
        roots[i + 1] = {zeror[i], zeroi[i]};

        if (zeroi[i] == 0.0)
            ++(*reals);
    }

    std::sort(
        roots + 1, roots + 5,
        [](const auto &x, const auto &y)
        {
            return x.real() < y.real();
        });

    return 0;
}
