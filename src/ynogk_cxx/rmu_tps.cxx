#include <algorithm>
#include <cmath>
#include <complex>

extern "C"
{
#include "ellCarlsons.h"
#include "rmu_tps.h"
#include "solve2345.h"
}

extern "C" int mutp(ptcl *th)
{
    th->mobseqmtp = false;
    if (th->a_spin == zero)
    {
        if (th->f1234[2] != zero)
        {
            th->mu_tp1 = sqrt(th->q / (th->lam2 + th->q));
            th->mu_tp2 = -th->mu_tp1;
        }
        else
        {
            th->mu_tp1 = fabs(th->muobs);
            th->mu_tp2 = -th->mu_tp1;
            th->mobseqmtp = true;
        }
        th->mu_reals = 2;
    }
    else if (th->lambda != zero)
    {
        double zeror[2], zeroi[2];
        quadraticSolve(-th->a2, th->a2 - th->lam2 - th->q, th->q, zeror, zeroi);
        th->mu_tp1 = std::sqrt(std::fabs(zeror[1]));
        double tmp = zeror[0];

        if (tmp >= zero)
        {
            th->mu_tp2 = std::sqrt(tmp);
            if (th->f1234[2] == zero)
            {
                if (fabs(th->muobs - th->mu_tp1) <= 1.e-4)
                    th->mu_tp1 = fabs(th->muobs);
                else
                    th->mu_tp2 = fabs(th->muobs);
                th->mobseqmtp = true;
            }
            th->mu_reals = 4;
        }
        else
        {
            if (th->f1234[2] != zero)
            {
                th->mu_tp2 = -th->mu_tp1;
            }
            else
            {
                th->mu_tp1 = fabs(th->muobs);
                th->mu_tp2 = -th->mu_tp1;
                th->mobseqmtp = true;
            }
            th->mu_reals = 2;
        }
    }
    else if (fabs(th->muobs) < one)
    {
        if (th->q <= zero)
        {
            if (th->f1234[2] != zero)
            {
                th->mu_tp2 = sqrt(-th->q) / fabs(th->a_spin);
            }
            else
            {
                /* ! a = B = zero. */
                th->mu_tp2 = fabs(th->muobs);
                th->mobseqmtp = true;
            }
            th->mu_reals = 4;
        }
        else
        {
            th->mu_tp2 = -one;
            th->mu_reals = 2;
        }
        th->mu_tp1 = one;
    }
    else
    {
        th->mu_tp1 = one;
        if (th->q <= zero && (sq(th->f1234[2]) +
                              sq(th->f1234[3])) > zero)
        {
            th->mu_tp2 = sqrt(-th->q) / fabs(th->a_spin);
            th->mu_reals = 4;
        }
        else
        {
            th->mu_tp2 = -one;
            th->mu_reals = 2;
        }
    }

    if (fabs(th->muobs) == one)
        th->mobseqmtp = true;
    if ((th->muobs < zero) && (th->mu_reals == 4))
    {
        double mutemp;
        mutemp = th->mu_tp1;
        th->mu_tp1 = -th->mu_tp2;
        th->mu_tp2 = -mutemp;
    }

    th->mutp2 = th->mu_tp1 * th->mu_tp1;
    th->mutp3 = th->mutp2 * th->mu_tp1;
    return 0;
}

int radiustp(ptcl *th)
{
    double f12341, b1, c1, d1, e1;

    f12341 = th->f1234[1];

    th->robs_eq_rtp = false;
    th->indrhorizon = false;

    c1 = th->a2 - th->lam2 - th->q;
    d1 = two * (th->q + sq(th->lambda - th->a_spin));
    e1 = -th->q * th->a2;

    double zeror[4], zeroi[4];
    quarticSolveDepressed(c1, d1, e1, zeror, zeroi);

    std::complex<double> rbb[4];
    th->r_reals = 0;
    for (int i = 0; i < 4; ++i)
    {
        rbb[i] = {zeror[i], zeroi[i]};

        if (zeroi[i] == 0.0)
            ++th->r_reals;
    }

    std::sort(
        std::begin(rbb), std::end(rbb),
        [](const auto &x, const auto &y)
        {
            return x.real() < y.real();
        });

    if (th->r_reals == 4)
    {
        if (f12341 == zero)
        {
            if (fabs(th->robs - std::real(rbb[3])) <= 1.e-4)
            {
                th->r_tp1 = th->robs;
                th->r_tp2 = infinity;
                th->cases = 1;
            }
            if (fabs(th->robs - std::real(rbb[1])) <= 1.e-4)
            {
                th->r_tp1 = th->robs;
                th->r_tp2 = std::real(rbb[2]);
                th->cases = 2;
            }
            if (fabs(th->robs - std::real(rbb[2])) <= 1.e-4)
            {
                th->r_tp1 = std::real(rbb[1]);
                th->r_tp2 = th->robs;
                th->cases = 2;
            }
            if (fabs(th->robs - std::real(rbb[0])) <= 1.e-4)
            {
                th->r_tp1 = -infinity;
                th->r_tp2 = th->robs;
                th->cases = 3;
                printf("radiustp(): wrong! 4 roots, cases = 3");
                exit(0);
            }
            th->robs_eq_rtp = true;
        }
        else
        {
            if (th->robs >= std::real(rbb[3]))
            {
                th->r_tp1 = std::real(rbb[3]);
                th->r_tp2 = infinity;
                th->cases = 1;
            }
            else if (fabs(th->robs - std::real(rbb[3])) <= 1.e-10)
            {
                th->r_tp1 = real(rbb[3]);
                th->r_tp2 = infinity;
                th->cases = 1;
                th->robs_eq_rtp = true;
                printf("radiustp(): p_r_LNRF === ', f12341, robs, rbb");
            }
            else
            {
                if (th->robs >= real(rbb[1]) &&
                    th->robs <= real(rbb[2]))
                {
                    th->r_tp1 = real(rbb[1]);
                    th->r_tp2 = real(rbb[2]);
                    th->cases = 2;
                }
                else if (fabs(th->robs - real(rbb[2])) <= 1.e-10)
                {
                    th->r_tp1 = real(rbb[1]);
                    th->r_tp2 = real(rbb[2]);
                    th->cases = 2;
                    th->robs_eq_rtp = true;
                }
                else
                {
                    if (real(rbb[0]) > th->rhorizon && th->robs <= real(rbb[0]))
                    {
                        printf("radiustp(): wrong! 4 roots,cases = 3'");
                        exit(0);
                        th->r_tp2 = real(rbb[0]);
                        th->r_tp1 = -infinity;
                    }
                    else
                    {
                        printf("radiustp(): wrong! 4 roots',robs,rbb");
                        exit(0);
                    }
                }
            }
        }
    }
    else if (th->r_reals == 2)
    {
        double r1[3];
        int j;
        j = 1;
        for (int i = 1; i < 5; i++)
        {
            if (imag(rbb[i - 1]) == zero)
            {
                r1[j] = real(rbb[i - 1]);
                j = j + 1;
            }
        }

        if (f12341 == zero)
        {
            if (fabs(th->robs - r1[2]) <= 1.e-4)
            {
                th->r_tp1 = th->robs;
                th->r_tp2 = infinity;
                th->cases = 1;
            }
            if (fabs(th->robs - r1[1]) <= 1.e-4)
            {
                th->r_tp1 = -infinity;
                th->r_tp2 = th->robs;
                printf(" radiustp(): wrong! 2 roots, cases = 3'");
                exit(0);
            }
            th->robs_eq_rtp = true;
        }
        else if (fabs(th->robs - r1[2]) <= 1.e-10)
        {
            th->r_tp1 = th->robs;
            th->r_tp2 = infinity;
            th->cases = 1;
        }
        else
        {
            if (th->robs >= r1[2])
            {
                th->r_tp1 = r1[2];
                th->r_tp2 = infinity;
                th->cases = 1;
            }
            else
            {
                if (r1[1] >= th->rhorizon && th->robs <= r1[1])
                {
                    printf("radiustp(): wrong! 2 roots, cases = 3");
                    exit(0);
                }
            }
        }
    }
    else if (th->r_reals == 0)
    {
        th->r_tp1 = zero;
        th->r_tp2 = infinity;
        th->cases = 1;
    }

    // printf( "eee = %f \n %f \n %f \n r_reals = %d \n  = %f \n %d \n", th->rhorizon,
    //	th->r_tp1, th->r_tp2, th->r_reals, th->f1234[1], th->cases );
    if (th->rhorizon > th->r_tp1 && th->rhorizon < th->r_tp2)
        th->indrhorizon = true;

    return 0;
}

double mu2p(ptcl *p, double mu, int t1, int t2)
{
    double mu2p = zero, tposition, tp2,
           b0, b1, b2, b3, g2, g3, tinf,
           p1, p2, pp, a4, b4, integ4[5], rff_p = zero;

    int index_p4[5], cases;
    unsigned int del;
    double _Complex dd[4];

    if (p->f1234[3] == zero && p->f1234[2] == zero && fabs(p->muobs) == one)
    {
        return zero;
    }
    if (p->a_spin == zero)
    {
        return (mu2p_Schwarzschild(p, mu, t1, t2));
    }

    a4 = zero;
    b4 = one;
    p->mobseqmtp = false;
    mutp(p);
    // equatorial plane motion.
    if (p->mu_tp1 == zero)
    {
        return zero;
    }

    // equations (26)-(29) in Yang & Wang (2012).

    b0 = -four * p->a2 * p->mutp3 + two * p->mu_tp1 * (p->a2 - p->lam2 - p->q);
    b1 = -two * p->a2 * p->mutp2 + one / three * (p->a2 - p->lam2 - p->q);
    b2 = -four / three * p->a2 * p->mu_tp1;
    b3 = -p->a2;

    g2 = three / four * (sq(b1) - b0 * b2);
    g3 = one / 16.0 * (three * b0 * b1 * b2 - two * sq3(b1) - sq(b0) * b3);

    // equation (30) in Yang & Wang (2012).
    if (fabs(mu - p->mu_tp1) > zero)
        tposition = b0 / (four * (mu - p->mu_tp1)) + b1 / four;
    else
        tposition = infinity;

    if (p->muobs < p->mu_tp1)
        tinf = b0 / four / (p->muobs - p->mu_tp1) + b1 / four;
    else
        tinf = infinity;

    root3(zero, -g2 / four, -g3 / four, dd, &del);
    index_p4[1] = 0;
    cases = 1;

    if (mu > p->mu_tp1 || mu < p->mu_tp2)
    {
        return (-one);
    }

    // equation (30) in Yang & Wang (2012).
    tp2 = b0 / four / (p->mu_tp2 - p->mu_tp1) + b1 / four;
    if (t1 == 0)
        p1 = zero;
    else
    {
        // equation (53) in Yang & Wang (2012).
        weierstrass_int_J3(tposition, infinity, dd, del, a4, b4,
                           index_p4, rff_p, integ4, cases);
        p1 = integ4[1];
    }
    if (t2 == 0)
        p2 = zero;
    else
    {
        weierstrass_int_J3(tp2, tposition, dd, del, a4, b4,
                           index_p4, rff_p, integ4, cases);
        p2 = integ4[1];
    }
    weierstrass_int_J3(tinf, tposition, dd, del, a4, b4,
                       index_p4, rff_p, integ4, cases);
    pp = integ4[1];

    // equation (54) in Yang & Wang (2012).
    if (p->mobseqmtp)
    {
        if (p->muobs == p->mu_tp1)
            mu2p = -pp + two * (t1 * p1 + t2 * p2);
        else
            mu2p = pp + two * (t1 * p1 + t2 * p2);
    }
    else
    {
        if (p->f1234[2] < zero)
            mu2p = pp + two * (t1 * p1 + t2 * p2);
        if (p->f1234[2] > zero)
            mu2p = -pp + two * (t1 * p1 + t2 * p2);
    }
    return (mu2p);
}

double mu2p_Schwarzschild(ptcl *p, double mu, int t1, int t2)
{
    double pp, p1, p2, BB, ant;

    if (p->f1234[3] == zero && p->f1234[2] == zero)
    {
        return (-two);
    }

    p->mobseqmtp = false;
    if (p->q > zero)
    {
        BB = sqrt(p->q);
        if (p->f1234[2] != zero)
        {
            p->mu_tp1 = sqrt(p->q / (p->lam2 + p->q));
            p->mu_tp2 = -p->mu_tp1;
        }
        else
        {
            p->mu_tp1 = p->muobs;
            p->mu_tp2 = -p->mu_tp1;
            p->mobseqmtp = true;
        }
        if (fabs(p->muobs) == one)
            p->mobseqmtp = true;

        pp = (asin(mu / p->mu_tp1) - asin(p->muobs / p->mu_tp1)) * p->mu_tp1 / BB;
        if (t1 == 0)
            p1 = zero;
        else
            p1 = (halfpi - asin(mu / p->mu_tp1)) * p->mu_tp1 / BB;

        if (t2 == 0)
            p2 = zero;
        else
            p2 = (asin(mu / p->mu_tp1) + halfpi) * p->mu_tp1 / BB;

        if (p->mobseqmtp)
        {
            if (p->muobs == p->mu_tp1)
                ant = -pp + two * (t1 * p1 + t2 * p2);
            else
                ant = pp + two * (t1 * p1 + t2 * p2);
        }
        else
            ant = sign(one, -p->f1234[2]) * pp + two * (t1 * p1 + t2 * p2);
    }
    else
    {
        ant = zero;
    }
    return (ant);
}
