#include "particle.hxx"
#include "rmu_tps.hxx"
#include <cmath>

double get_sign_pth(double f12342, double mu_tp1, double mu_tp2, double mu)
{
    double sign_pth = std::copysign(1.0, f12342);

    if (f12342 == 0.0)
    {
        f12342 = mu_tp1 + mu_tp2 - 2 * mu;
        sign_pth = std::copysign(1.0, f12342);

        if (f12342 == 0.0)
            sign_pth = 0.0;
    }

    return sign_pth;
}

void Get_mu_t1_t2_New2(double p, double f12342, double p_mt1_mt2,
                       double muobs, double mu_tp1, double mu_tp2, double PI1_p, int *t1, int *t2)
{
    double sign_pth = get_sign_pth(f12342, mu_tp1, mu_tp2, muobs);

    if (sign_pth == 0.0)
    {
        *t1 = *t2 = 0.0;
        return;
    }

    p = (p + sign_pth * PI1_p) / p_mt1_mt2 - 1.0;

    *t1 = std::ceil(0.5 * p);
    *t2 = std::ceil(0.5 * (p - sign_pth));
}

int Get_Integrations_of_Theta_part(ptcl *pt, double p, double *phit, double *timet,
                                   double *mucos, double *sign_pth, int *tm1, int *tm2)
{
    double a_spin = pt->a_spin;
    double a2 = pt->a2;
    double lambda = pt->lambda;
    double lam2 = pt->lam2;
    double q = pt->q;
    double muobs = pt->muobs;

    double mu_tp1 = pt->mu_tp1;
    double mu_tp12 = mu_tp1 * mu_tp1;
    double mu_tp2 = pt->mu_tp2;
    double mobseqmtp = pt->mobseqmtp;

    double pp_phi, pp_t;
    double p1_phi, p1_t;
    double p2_phi, p2_t;
    double tmu, u;

    *tm1 = 0;
    *tm2 = 0;
    if (pt->f1234[3] == 0.0 && pt->f1234[2] == 0.0 && fabs(muobs) == 1.0)
    {
        *sign_pth = 0.0;
        *mucos = muobs;
        *timet = 0.0;
        *phit = 0.0;
        return 0;
    }
    if (muobs == 0.0 && (fabs(lambda) < fabs(a_spin)) && q == 0.0)
    {
        *sign_pth = 0.0;
        *timet = 0.0;
        *phit = 0.0;
        *mucos = 0.0;
        return 0;
    }

    if (fabs(mu_tp1) < 1.e-11)
    {
        *sign_pth = 0.0;
        *timet = 0.0;
        *phit = 0.0;
        *mucos = 0.0;
        return 0;
    }

    if (a_spin == 0.0)
    {
        *timet = 0.0;
        // phyt_schwarz(p, pt->f1234[3], pt->f1234[2], lambda, q,
        //	sinobs, muobs, scal, phyt, mucos, t1, t2, sign_pth );
        return 0;
    }

    tmu = weierstrassP(p + PI01, g2, g3, dd, del);
    // equation (32) in Yang & Wang (2013).
    *mucos = mu_tp1 + b0 / (four * tmu - b1);
    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Now we get the value of parameter sign_pth
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    u = p + PI01;
    if (u <= 0.0)
        *sign_pth = -1.0;
    else
    {
        u = fmod(u, period_wp);
        if (u <= half_period_wp)
            *sign_pth = 1.0;
        else
            *sign_pth = -1.0;
    }

    /***********************************************************/
    index_p4[1] = 0;
    cases_int = 1;
    weierstrass_int_J3(tobs, tmu, dd, del, a4, b4,
                       index_p4, rff_p, integ4, cases_int);
    double pp = integ4[1];
    double p1 = PI0 - pp;
    double p2 = p_mt1_mt2 - p1;

    int t1, t2;
    Get_mu_t1_t2_New(p, pt->f1234[2], mobseqmtp, p_mt1_mt2,
                     muobs, mu_tp1, mu_tp2, &t1, &t2);

    *tm1 = t1;
    *tm2 = t2;

    index_p4[1] = -1;
    index_p4[2] = -2;
    index_p4[3] = 0;
    index_p4[4] = -4;

    /*************integration for pp part*********************************/
    if (lambda != 0.0)
    {
        cases_int = 2;
        weierstrass_int_J3(tobs, tmu, dd, del, -tplus,
                           b4, index_p4, fabs(pp), integ4, cases_int);
        weierstrass_int_J3(tobs, tmu, dd, del, -tminus,
                           b4, index_p4, fabs(pp), integ14, cases_int);
        // equation (72) in Yang & Wang (2012).
        pp_phi = lambda * (pp / (1.0 - mu_tp12) +
                           integ4[2] * Wmup - integ14[2] * Wmum);
    }
    else
        pp_phi = 0.0;

    cases_int = 4;
    weierstrass_int_J3(tobs, tmu, dd, del, h, b4,
                       index_p4, fabs(pp), integ, cases_int);

    // equation (71) in Yang & Wang (2012).
    pp_t = a2 * (pp * mu_tp12 + integ[2] * mu_tp1 * b0 / two + integ[4] * sq(b0) / sixteen);
    /*printf( " pp_theta  = %f  %f  %f %f  %f \n ", mu_tp12, integ[2], integ[4], mu_tp1, b0 );
    printf( " pp_theta  = %f  %f  %f %f  %f \n ", tobs, tmu, pp, h, b4 );
    printf("%20.16f + %20.16fi \n", creal(dd[1]), cimag(dd[1]));
    printf("%20.16f + %20.16fi \n", creal(dd[2]), cimag(dd[2]));
    printf("%20.16f + %20.16fi \n", creal(dd[3]), cimag(dd[3]));
    printf( " muobs = %40.35f  %40.35f  %40.35f \n ", muobs, 1.0, muobs - 1.0 );*/

    /*************integration for p1 part*********************************/
    if (t1 == 0)
    {
        p1_phi = 0.0;
        p1_t = 0.0;
    }
    else
    {
        if (lambda != 0.0)
        {
            // if (PI1_phi == 0.0)
            // {
            cases_int = 2;
            weierstrass_int_J3(tobs, infinity, dd, del,
                               -tplus, b4, index_p4, PI0, integ4, cases_int);
            weierstrass_int_J3(tobs, infinity, dd, del,
                               -tminus, b4, index_p4, PI0, integ14, cases_int);
            // equation (72) in Yang & Wang (2012).
            double PI1_phi = lambda * (PI0 / (1.0 - mu_tp12) +
                                       integ4[2] * Wmup - integ14[2] * Wmum);
            // }
            // equation (51) in Yang & Wang (2012).
            p1_phi = PI1_phi - pp_phi;
        }
        else
            p1_phi = 0.0;

        // if (PI1_time == 0.0)
        // {
        cases_int = 4;
        weierstrass_int_J3(tobs, infinity, dd, del,
                           h, b4, index_p4, PI0, integ, cases_int);
        // equation (62) in Yang & Wang (2012).
        double PI1_time = a2 * (PI0 * mu_tp12 + integ[2] * mu_tp1 * b0 / two + integ[4] * b0 * b0 / sixteen);
        // }
        // equation (51) in Yang & Wang (2012).
        p1_t = PI1_time - pp_t;
    }
    /*************integration for p2 part*********************************/
    if (t2 == 0)
    {
        p2_phi = 0.0;
        p2_t = 0.0;
    }
    else
    {
        if (lambda != 0.0)
        {
            // if (PI2_phi == 0.0)
            // {
            cases_int = 2;
            weierstrass_int_J3(tp2, tobs, dd, del,
                               -tplus, b4, index_p4, PI2_p, integ4, cases_int);
            weierstrass_int_J3(tp2, tobs, dd, del,
                               -tminus, b4, index_p4, PI2_p, integ14, cases_int);
            // equation (72) in Yang & Wang (2013).
            double PI2_phi = lambda * (PI2_p / (1.0 - mu_tp12) +
                                       integ4[2] * Wmup - integ14[2] * Wmum);
            // }
            // equation (51) in Yang & Wang (2013).
            p2_phi = PI2_phi + pp_phi;
        }
        else
            p2_phi = 0.0;

        // if (PI2_time == 0.0)
        // {
        cases_int = 4;
        weierstrass_int_J3(tp2, tobs, dd, del, h, b4,
                           index_p4, PI2_p, integ, cases_int);
        // equation (71) in Yang & Wang (2012).
        double PI2_time = a2 * (PI2_p * mu_tp12 + integ[2] * mu_tp1 * b0 / two + integ[4] * b0 * b0 / sixteen);
        // }
        // equation (51) in Yang & Wang (2012).
        p2_t = PI2_time + pp_t;
    }

    /*********************************************************************/
    // equation (52) in Yang & Wang (2012).
    if (mobseqmtp)
    {
        if (muobs == mu_tp1)
        {
            *phit = -pp_phi + two * (t1 * p1_phi + t2 * p2_phi);
            *timet = -pp_t + two * (t1 * p1_t + t2 * p2_t);
            // printf( "time_theta1 = %f  %f %f \n ", pp_t, p1_t, p2_t );
        }
        else
        {
            *phit = pp_phi + two * (t1 * p1_phi + t2 * p2_phi);
            *timet = pp_t + two * (t1 * p1_t + t2 * p2_t);
            // printf( "time_theta2 = %f  %f %f \n ", pp_t, p1_t, p2_t );
        }
    }
    else
    {
        if (pt->f1234[2] < 0.0)
        {
            *phit = pp_phi + two * (t1 * p1_phi + t2 * p2_phi);
            *timet = pp_t + two * (t1 * p1_t + t2 * p2_t);
            // printf( "time_theta3 = %f  %f %f \n ", pp_t, p1_t, p2_t );
        }
        if (pt->f1234[2] > 0.0)
        {
            *phit = -pp_phi + two * (t1 * p1_phi + t2 * p2_phi);
            *timet = -pp_t + two * (t1 * p1_t + t2 * p2_t);
            // printf( "time_theta4 = %f  %f %f \n ", pp_t, p1_t, p2_t );
        }
    }
    return 0;
}

// int Integration_Theta_part_Settings(ptcl *pt)
// {
//     double a_spin = pt->a_spin;
//     double a2 = pt->a2;
//     double lambda = pt->lambda;
//     double lam2 = pt->lam2;
//     double q = pt->q;
//     double muobs = pt->muobs;

//     mutp(pt);
//     double mu_tp1 = pt->mu_tp1;
//     double mu_tp12 = sq(mu_tp1);
//     double mu_tp2 = pt->mu_tp2;
//     double mobseqmtp = pt->mobseqmtp;

//     if (mu_tp1 == 0.0)
//     {
//         return 0;
//     }

//     if (a_spin == 0.0)
//     {
//         return 0;
//     }
//     double a4 = 0.0;
//     double  b4 = 1.0;

//     // equations (26)-(29) in Yang & Wang (2013).
//     b0 = -four * a2 * pt->mutp3 + two * pt->mu_tp1 * (a2 - lam2 - q);
//     b1 = -two * a2 * pt->mutp2 + 1.0 / three * (a2 - lam2 - q);
//     double b2 = -four / three * a2 * pt->mu_tp1;
//     double b3 = -a2;

//     /* equation (31) in Yang & Wang (2012). */
//     g2 = three / four * (sq(b1) - b0 * b2);
//     g3 = 1.0 / 16.0 * (three * b0 * b1 * b2 - two * sq3(b1) - sq(b0) * b3);

//     root3(0.0, -g2 / four, -g3 / four, dd, &del);

//     // equation (30) in Yang & Wang (2012).
//     if (muobs < mu_tp1)
//         tobs = b0 / four / (muobs - mu_tp1) + b1 / four;
//     else
//         tobs = infinity;

//     if (mu_tp1 < 1.0)
//     {
//         // equation (64) in Yang & Wang (2012).
//         Wmum = b0 / (eight * sq(-1.0 - mu_tp1));
//         Wmup = b0 / (eight * sq(1.0 - mu_tp1));
//         tminus = b0 / four / (-1.0 - mu_tp1) + b1 / four;
//         tplus = b0 / four / (1.0 - mu_tp1) + b1 / four;
//     }
//     index_p4[1] = 0;
//     cases_int = 1;
//     weierstrass_int_J3(tobs, infinity, dd, del, a4, b4,
//                        index_p4, rff_p, integ04, cases_int);
//     PI0 = integ04[1];
//     /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
//     tp2 = b0 / four / (mu_tp2 - mu_tp1) + b1 / four;
//     weierstrass_int_J3(tp2, infinity, dd, del, a4, b4,
//                        index_p4, rff_p, integ14, cases_int);
//     half_period_wp = integ14[1];
//     period_wp = two * half_period_wp;
//     /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
//     /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/

//     // equation (34) in Yang & Wang (2013).
//     if (pt->f1234[2] < 0.0)
//         PI01 = -PI0;
//     else
//         PI01 = PI0;

//     /***********************************************************/
//     h = -b1 / four;

//     // equation (51) in Yang & Wang (2012).
//     p_mt1_mt2 = half_period_wp;
//     PI1_p = PI0;
//     PI2_p = p_mt1_mt2 - PI0;

//     // PI1_phi = 0.0;
//     // PI2_phi = 0.0;
//     // PI1_time = 0.0;
//     // PI2_time = 0.0;

//     /*index_p4[1] = -1;
//     index_p4[2] = -2;
//     index_p4[3] = 0;
//     index_p4[4] = -4;*/

//     // Get_mu_t1_t2_New( p, pt->f1234[2], mobseqmtp, p_mt1_mt2,
//     //	muobs, mu_tp1, mu_tp2, &t1, &t2 );
//     return 0;
// }