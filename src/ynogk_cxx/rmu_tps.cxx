/*
 * common_src/rmu_tps.c
 *
 *     PURPOSE: th module aims on computing the four Boyer-Lindquist
 *              coordinates (r,\theta,\phi,t) and the affine
 *              parameter \sigam of the Kerr space-time.
 *
 *     AUTHOR:        Yang & Wang (2012)
 *     DATE WRITTEN:  4 Jan 2012
 *
 *     C language Version:   Yang Xiao-lin  2022-11-22.
 *
 * Author       Yang Xiao-lin
 *
 * City         Kun-ming, Yunnan Provice, China.
 *
 * 2022-11-29   Starting the writting of the module.
 */

#include "rmu_tps.hxx"
// #include "ConstantsUnits.h"
#include "ellCarlsons.hxx"
#include "particle.hxx"
#include <array>
#include <complex>

extern "C"
{
#include "solve2345.h"
}

/*
!*     PURPOSE: Returns the coordinates of turning points \mu_tp1 and \mu_tp2 of poloidal motion, judges
!*                whether the initial poloidal angle \theta_{obs} is one of turning points, if
!*                it is true then mobseqmtp=.TRUE..
!*     INPUTS:   f12342---------p_2, the \theta component of four momentum of the photon measured
!*                              under the LNRF, see equation (84) in Yang & Wang (2012).
!*               sinobs,muobs---sinobs=sin(\theta_{obs}), muobs=cos(\theta_{obs}), where
!*                              \theta_{obs} is the inclination angle of the observer.
!*               a_spin---------spin of black hole, on interval (-1,1).
!*               lambda,q-------motion constants, defined by lambda=L_z/E, q=Q/E^2.
!*     OUTPUTS:  mu_tp1, mu_tp2----the turning points, between which the poloidal motion of
!*                                 the photon was confined, and mu_tp2 <= mu_tp1.
!*               reals------number of real roots of equation \Theta_\mu(\mu)=0.
!*               mobseqmtp---If mobseqmtp=.TRUE., then muobs equals to be one of the turning points.
!*     ROUTINES CALLED: NONE
!*     ACCURACY:   Machine.
!*     AUTHOR:     Yang & Wang (2012)
!*     DATE WRITTEN:  4 Jan 2012
!*     REVISIONS:
!*     C VERSION:  Yang Xiao-lin    2022-11-30.
!*/

std::array<double, 2> mutp_new(ptcl *th)
{
#undef max
    double mu_plus2, mu_minus2;

    if (th->a2 <= 0.0)
    {
        if (th->lam2 + th->q <= 0.0)
        {
            mu_plus2 = th->muobs * th->muobs;
            mu_minus2 = infinity;
            th->mu_tp1 = th->muobs;
            th->mu_tp2 = th->muobs;
        }
        else
        {
            mu_plus2 = th->q / (th->lam2 + th->q);
            mu_minus2 = infinity;
            th->mu_tp1 = std::sqrt(mu_plus2);
            th->mu_tp2 = -th->mu_tp1;
        }
    }
    else
    {
        if (th->lam2 <= 0.0)
        {
            mu_plus2 = 1.0;
            mu_minus2 = th->q / th->a2;
        }
        else
        {
            double zeror[2], zeroi[2];
            quadraticSolve(th->a2, th->lam2 + th->q - th->a2, -th->q, zeror, zeroi);
            mu_plus2 = zeror[1];
            mu_minus2 = -zeror[0];
        }

        if (mu_minus2 > 0.0)
        {
            th->mu_tp1 = std::sqrt(mu_plus2);
            th->mu_tp2 = -th->mu_tp1;
        }
        else
        {
            if (th->muobs > 0.0)
            {
                th->mu_tp1 = std::sqrt(mu_plus2);
                th->mu_tp2 = std::sqrt(-mu_minus2);
            }
            else if (th->muobs < 0.0)
            {
                th->mu_tp1 = -std::sqrt(-mu_minus2);
                th->mu_tp2 = -std::sqrt(mu_plus2);
            }
            else
            {
                th->mu_tp1 = 0.0;
                th->mu_tp2 = 0.0;
            }
        }
    }

    mu_plus2 = std::max(mu_plus2, th->muobs * th->muobs);
    mu_minus2 = std::max(mu_minus2, -th->muobs * th->muobs);
    th->mu_tp1 = std::max(th->mu_tp1, th->muobs);
    th->mu_tp2 = std::min(th->mu_tp2, th->muobs);

    th->mutp2 = th->mu_tp1 * th->mu_tp1;
    th->mutp3 = th->mutp2 * th->mu_tp1;

    return {mu_plus2, mu_minus2};
}

int mutp(ptcl *th)
{
    th->mobseqmtp = false;
    if (th->a_spin == zero)
    {
        if (th->f1234[2] != zero)
        {
            th->mu_tp1 = sqrt(th->q /
                              (th->lam2 + th->q));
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
    else
    {
        if (th->lambda != zero)
        {
            double zeror[2], zeroi[2];
            quadraticSolve(th->a2, th->lam2 + th->q - th->a2, -th->q, zeror, zeroi);
            th->mu_tp1 = std::sqrt(zeror[1]);
            double tmp = -zeror[0];

            if (tmp <= zero)
            {
                th->mu_tp2 = std::sqrt(-tmp);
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
        else
        {
            if (fabs(th->muobs) < one)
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

/*
!*     PURPOSE: Returns the coordinates of turning points r_tp1 and r_tp2 of radial motion, judges
!*                whether the initial radius robs is one of turning points, if
!*                it is true then robs_eq_rtp=.TRUE.. And if r_tp1 less or equal r_horizon,
!*                then indrhorizon=.TRUE. Where r_horizon is the radius of the event horizon.
!*     INPUTS:   f12341---------p_r, the r component of four momentum of the photon measured
!*                              under the LNRF, see equation (83) in Yang & Wang (2012).
!*               a_spin---------spin of black hole, on interval (-1,1).
!*               robs-----------radial coordinate of the observer.
!*               lambda,q-------motion constants, defined by lambda=L_z/E, q=Q/E^2.
!*     OUTPUTS:  r_tp1, r_tp2----the turning points, between which the radial motion of
!*                                 the photon was confined, and r_tp2 >= r_tp1.
!*               bb(1:4)----roots of equation R(r)=0.
!*               reals------number of real roots of equation R(r)=0.
!*               robs_eq_rtp---If robs_eq_rtp=.TRUE., then robs equal to be one of turning points.
!*               cases-------If r_tp2=infinity, then cases=1, else cases=2.
!*               indrhorizon----if r_tp1 less or equals r_horizon, indrhorizon=.TRUE..
!*     ROUTINES CALLED: root4
!*     ACCURACY:   Machine.
!*     AUTHOR:     Yang & Wang (2012)
!*     DATE WRITTEN:  4 Jan 2012
!*     REVISIONS:
!*
!*     C VERSION:  Yang Xiao-lin    2022-11-30.
!*/
int radiustp(ptcl *th)
{
    double f12341, b1, c1, d1, e1;

    f12341 = th->f1234[1];

    th->robs_eq_rtp = false;
    th->indrhorizon = false;

    b1 = zero;
    c1 = th->a2 - th->lam2 - th->q;
    d1 = two * (th->q + sq(th->lambda - th->a_spin));
    e1 = -th->q * th->a2;
    root4(b1, c1, d1, e1, th->rbb, &(th->r_reals));

    /*printf("a = %f \n lambda = %f \n q = %f \n", th->a_spin, th->lambda, th->q);

    printf("111 = %d  robs = %f \n", th->r_reals, th->robs);
    printf("%20.16f + %20.16fi \n", std::real(th->rbb[1]), std::imag(th->rbb[1]));
    printf("%20.16f + %20.16fi \n", std::real(th->rbb[2]), std::imag(th->rbb[2]));
    printf("%20.16f + %20.16fi \n", std::real(th->rbb[3]), std::imag(th->rbb[3]));
    printf("%20.16f + %20.16fi \n", std::real(th->rbb[4]), std::imag(th->rbb[4]));
    printf("b1 = %f \n c1 = %f \n d1 = %f \n e1 = %f \n", b1, c1, d1, e1);*/

    if (th->r_reals == 4)
    {
        if (f12341 == zero)
        {
            if (fabs(th->robs - std::real(th->rbb[4])) <= 1.e-4)
            {
                th->r_tp1 = th->robs;
                th->r_tp2 = infinity;
                th->cases = 1;
            }
            if (fabs(th->robs - std::real(th->rbb[2])) <= 1.e-4)
            {
                th->r_tp1 = th->robs;
                th->r_tp2 = std::real(th->rbb[3]);
                th->cases = 2;
            }
            if (fabs(th->robs - std::real(th->rbb[3])) <= 1.e-4)
            {
                th->r_tp1 = std::real(th->rbb[2]);
                th->r_tp2 = th->robs;
                th->cases = 2;
            }
            if (fabs(th->robs - std::real(th->rbb[1])) <= 1.e-4)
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
            if (th->robs >= std::real(th->rbb[4]))
            {
                th->r_tp1 = std::real(th->rbb[4]);
                th->r_tp2 = infinity;
                th->cases = 1;
                /*printf( "tttgg = %f \n %f \n %f \n ", th->robs,
                    std::real( th->rbb[4] ), infinity );
                printf("%20.16f + %20.16fi \n", std::real( th->rbb[1] ), std::imag( th->rbb[1] ));
                printf("%20.16f + %20.16fi \n", std::real( th->rbb[2] ), std::imag( th->rbb[2] ));
                printf("%20.16f + %20.16fi \n", std::real( th->rbb[3] ), std::imag( th->rbb[3] ));
                printf("%20.16f + %20.16fi \n", std::real( th->rbb[4] ), std::imag( th->rbb[4] ));
                printf( "r_tp1 = %f \n %f \n ", th->r_tp1,
                    th->r_tp2 ); */
            }
            else if (fabs(th->robs - std::real(th->rbb[4])) <= 1.e-10)
            {
                th->r_tp1 = std::real(th->rbb[4]);
                th->r_tp2 = infinity;
                th->cases = 1;
                th->robs_eq_rtp = true;
                printf("radiustp(): p_r_LNRF === ', f12341, robs, rbb");
            }
            else
            {
                if (th->robs >= std::real(th->rbb[2]) &&
                    th->robs <= std::real(th->rbb[3]))
                {
                    th->r_tp1 = std::real(th->rbb[2]);
                    th->r_tp2 = std::real(th->rbb[3]);
                    th->cases = 2;
                }
                else if (fabs(th->robs - std::real(th->rbb[3])) <= 1.e-10)
                {
                    th->r_tp1 = std::real(th->rbb[2]);
                    th->r_tp2 = std::real(th->rbb[3]);
                    th->cases = 2;
                    th->robs_eq_rtp = true;
                }
                else
                {
                    if (std::real(th->rbb[1]) > th->rhorizon && th->robs <= std::real(th->rbb[1]))
                    {
                        printf("radiustp(): wrong! 4 roots,cases = 3'");
                        exit(0);
                        th->r_tp2 = std::real(th->rbb[1]);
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
            if (std::imag(th->rbb[i]) == zero)
            {
                r1[j] = std::real(th->rbb[i]);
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
            //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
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
            //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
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

/*
!*     PURPOSE:  Computes the value of parameter p from \mu coordinate. In other words, to compute
!*               the \mu part of integral of equation (24), using formula (54) in Yang & Wang (2012).
!*               (54) is: p=-sign(p_\theta)*p_0+2*t1*p_2+2*t2*p_2. where p_\theta is initial \theta
!*               component of 4 momentum of photon.
!*     INPUTS:   f12342---------p_\theta, which is the \theta component of four momentum of a photon
!*                              measured under the LNRF, see equation (84) in Yang & Wang (2012).
!*               f12343---------p_\phi, which is the \phi component of four momentum of a photon
!*                              measured under the LNRF, see equation (85) in Yang & Wang (2012).
!*               sinobs,muobs---sinobs=sin(\theta_{obs}), muobs=cos(\theta_{obs}), where
!*                              \theta_{obs} is the inclination angle of the observer.
!*               a_spin---------spin of black hole, on interval (-1,1).
!*               lambda,q-------motion constants, defined by lambda=L_z/E, q=Q/E^2.
!*               t1,t2----------Number of photon meets the turning points \mu_tp1 and \mu_tp2
!*                              respectively.
!*               scal-----------a dimentionless parameter to control the size of the images.
!*                              Which is usually be set to 1.D0.
!*               mu-------------\mu coordinate of photon.
!*     OUTPUTS:  value of \mu part of integral of (24).
!*     ROUTINES CALLED: mu2p_schwartz, mutp, root3, weierstrass_int_J3
!*     ACCURACY:   Machine.
!*     AUTHOR:     Yang & Wang (2012)
!*     DATE WRITTEN:  4 Jan 2012
!*     REVISIONS:
!*
!*
!*     C VERSION:  Yang Xiao-lin    2022-12-08.
!*/
double mu2p(ptcl *p, double mu, int t1, int t2)
{
    double mu2p = zero, tposition, tp2,
           b0, b1, b2, b3, g2, g3, tinf,
           p1, p2, pp, a4, b4, integ4[5], rff_p = zero;

    int index_p4[5], cases;
    unsigned int del;
    std::complex<double> dd[4];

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

/*
!*     PURPOSE:  Computes the value of parameter p from \mu coordinate. In other words, to compute
!*               the \mu part of integral of equation (24), using formula (54) in Yang & Wang (2012).
!*               (54) is: p=-sign(p_\theta)*p_0+2*t1*p_2+2*t2*p_2. where p_\theta is initial \theta
!*               component of 4 momentum of photon.
!*               And black hole spin is zero.
!*     INPUTS:   f12342---------p_\theta, which is the \theta component of four momentum of a photon
!*                              measured under the LNRF, see equation (84) in Yang & Wang (2012).
!*               f12343---------p_\phi, which is the \phi component of four momentum of a photon
!*                              measured under the LNRF, see equation (85) in Yang & Wang (2012).
!*               sinobs,muobs---sinobs=sin(\theta_{obs}), muobs=cos(\theta_{obs}), where
!*                              \theta_{obs} is the inclination angle of the observer.
!*               lambda,q-------motion constants, defined by lambda=L_z/E, q=Q/E^2.
!*               t1,t2----------Number of photon meets the turning points \mu_tp1 and \mu_tp2
!*                              respectively.
!*               scal-----------a dimentionless parameter to control the size of the images.
!*                              Which is usually be set to 1.D0.
!*               mu-------------\mu coordinate of photon.
!*     OUTPUTS:  mu2p-----------value of \mu part of integral of (24).
!*     ROUTINES CALLED: NONE.
!*     ACCURACY:   Machine.
!*     AUTHOR:     Yang & Wang (2012)
!*     DATE WRITTEN:  4 Jan 2012
!*     REVISIONS:
!*
!*
!*
!*     C VERSION:  Yang Xiao-lin    2022-12-10.
!*
!*/
double mu2p_Schwarzschild(ptcl *p, double mu, int t1, int t2)
{
    double pp, p1, p2, BB, ant;

    if (p->f1234[3] == zero && p->f1234[2] == zero)
    {
        return (-two);
        /* this Theta=q(1-mu^2),so if B=0,then q=0.
        so Theta_mu=0 for ever.But we do not need to
        consider it,for q=0,so the next part means
        that it will return zero value. */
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
