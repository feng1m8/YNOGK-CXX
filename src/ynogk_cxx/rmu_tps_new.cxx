#include <array>
#include <cmath>
#include <functional>

#include "particle.hxx"
extern "C"
{
#include "solve2345.h"
}

std::pair<double, double> mutp(ptcl &pt)
{
    constexpr double infinity = 1.0e100;

    double mu_plus2, mu_minus2;

    const auto sqrt = [&pt](double &mu_plus2, auto greater)
    {
        if (greater(mu_plus2, pt.mu2))
        {
            return std::sqrt(mu_plus2);
        }
        else
        {
            mu_plus2 = pt.mu2;
            return std::fabs(pt.muobs);
        }
    };

    if (pt.a2 > 0.0)
    {
        if (pt.lam2 > 0.0)
        {
            double zeror[2], zeroi[2];
            quadraticSolve(pt.a2, pt.lam2 + pt.q - pt.a2, -pt.q, zeror, zeroi);
            mu_minus2 = zeror[0];
            mu_plus2 = zeror[1];
        }
        else
        {
            mu_plus2 = 1.0;
            mu_minus2 = -pt.q / pt.a2;
        }

        if (mu_minus2 < 0.0)
        {
            pt.mu_tp1 = sqrt(mu_plus2, std::greater<double>());
            pt.mu_tp2 = -pt.mu_tp1;
        }
        else
        {
            if (pt.muobs > 0.0)
            {
                pt.mu_tp1 = sqrt(mu_plus2, std::greater<double>());
                pt.mu_tp2 = sqrt(mu_minus2, std::less<double>());
            }
            else if (pt.muobs < 0.0)
            {
                pt.mu_tp1 = -sqrt(mu_minus2, std::less<double>());
                pt.mu_tp2 = -sqrt(mu_plus2, std::greater<double>());
            }
            else
            {
                pt.mu_tp1 = 0.0;
                pt.mu_tp2 = 0.0;
            }
        }
    }
    else
    {
        if (pt.lam2 + pt.q > 0.0)
        {
            mu_plus2 = pt.q / (pt.lam2 + pt.q);
            mu_minus2 = -infinity;
            pt.mu_tp1 = sqrt(mu_plus2, std::greater<double>());
            pt.mu_tp2 = -pt.mu_tp1;
        }
        else
        {
            mu_plus2 = pt.mu2;
            mu_minus2 = -infinity;
            pt.mu_tp1 = pt.muobs;
            pt.mu_tp2 = pt.muobs;
        }
    }

    return {mu_plus2, -mu_minus2};
}
