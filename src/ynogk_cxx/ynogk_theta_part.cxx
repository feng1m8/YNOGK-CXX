/*
 * common_src/yongk_theta_part.c
 *
 * This module aim on solve cubic and quartic polynomial equations.
 * One can use these subroutine root3 and root4 to find roots of cubic and
 * quartic equations respectively.
 *
 * Author       Yang Xiao-lin
 *
 * Date         2022-12-15
 *
 * City         Kun-ming Yunnan Provice, China
 *
 * 2022-12-15   Stating the writting of the module.
 */

#include "ynogk_theta_part.hxx"
#include "ellCarlsons.hxx"
#include "ellfunctions.hxx"
#include "rmu_tps.hxx"

/*****************************************************************************\
!*
!*  Private Variables for this module.
!*
\*****************************************************************************/
static std::complex<double> dd[4];
static unsigned int del;
// static int t1, t2;

static int index_p4[5], cases_int;
static double rff_p = zero, integ[5], integ4[5], integ04[5], integ14[5];
// static int N_temp, tt1, tt2;

static double a4, b4;

static int mobseqmtp;
static double b0, b1, g2, g3;

static double tobs, tp2;
static double Wmum, Wmup, tminus, tplus;

static double PI0, PI01;

static double half_period_wp;
static double period_wp;

static double h;

static double p_mt1_mt2;
static double PI1_p, PI2_p;
// static double PI1_phi, PI2_phi;
// static double PI1_time, PI2_time;
/*****************************************************************************/
/*****************************************************************************/

/*
!*
!*
!*     C VERSION:  Yang Xiao-lin    2022-12-15.
!*
!*/
int Integration_Theta_part_Settings(ptcl *pt)
{
    double a_spin = pt->a_spin;
    double a2 = pt->a2;
    double lambda = pt->lambda;
    double lam2 = pt->lam2;
    double q = pt->q;
    double muobs = pt->muobs;

    mutp(pt);
    double mu_tp1 = pt->mu_tp1;
    double mu_tp12 = sq(mu_tp1);
    double mu_tp2 = pt->mu_tp2;
    double mobseqmtp = pt->mobseqmtp;

    if (mu_tp1 == zero)
    {
        // photons are confined in the equatorial plane,
        // so the integrations about \theta are valished.
        /**sign_pth = zero;
        *timet = zero;
        *phit = zero;
        *mucos = zero;
        count_num = count_num + 1;
*tm1 = 0;
*tm2 = 0;*/
        return 0;
    }

    if (a_spin == zero)
    {
        //*timet = zero;
        // phyt_schwarz(p, pt->f1234[3], pt->f1234[2], lambda, q,
        //	sinobs, muobs, scal, phyt, mucos, t1, t2, sign_pth );
        // count_num = count_num + 1;
        return 0;
    }
    a4 = zero;
    b4 = one;

    // equations (26)-(29) in Yang & Wang (2013).
    b0 = -four * a2 * pt->mutp3 + two * pt->mu_tp1 * (a2 - lam2 - q);
    b1 = -two * a2 * pt->mutp2 + one / three * (a2 - lam2 - q);
    double b2 = -four / three * a2 * pt->mu_tp1;
    double b3 = -a2;

    /* equation (31) in Yang & Wang (2012). */
    g2 = three / four * (sq(b1) - b0 * b2);
    g3 = one / 16.0 * (three * b0 * b1 * b2 - two * sq3(b1) - sq(b0) * b3);

    root3(zero, -g2 / four, -g3 / four, dd, &del);

    // equation (30) in Yang & Wang (2012).
    if (muobs < mu_tp1)
        tobs = b0 / four / (muobs - mu_tp1) + b1 / four;
    else
        tobs = infinity;

    if (mu_tp1 < one)
    {
        // equation (64) in Yang & Wang (2012).
        Wmum = b0 / (eight * sq(-one - mu_tp1));
        Wmup = b0 / (eight * sq(one - mu_tp1));
        tminus = b0 / four / (-one - mu_tp1) + b1 / four;
        tplus = b0 / four / (one - mu_tp1) + b1 / four;
    }
    index_p4[1] = 0;
    cases_int = 1;
    weierstrass_int_J3(tobs, infinity, dd, del, a4, b4,
                       index_p4, rff_p, integ04, cases_int);
    PI0 = integ04[1];
    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    tp2 = b0 / four / (mu_tp2 - mu_tp1) + b1 / four;
    weierstrass_int_J3(tp2, infinity, dd, del, a4, b4,
                       index_p4, rff_p, integ14, cases_int);
    half_period_wp = integ14[1];
    period_wp = two * half_period_wp;
    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
    /*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/

    // equation (34) in Yang & Wang (2013).
    if (pt->f1234[2] < zero)
        PI01 = -PI0;
    else
        PI01 = PI0;

    /***********************************************************/
    h = -b1 / four;

    // equation (51) in Yang & Wang (2012).
    p_mt1_mt2 = half_period_wp;
    PI1_p = PI0;
    PI2_p = p_mt1_mt2 - PI0;

    // PI1_phi = zero;
    // PI2_phi = zero;
    // PI1_time = zero;
    // PI2_time = zero;

    /*index_p4[1] = -1;
    index_p4[2] = -2;
    index_p4[3] = 0;
    index_p4[4] = -4;*/

    // Get_mu_t1_t2_New( p, pt->f1234[2], mobseqmtp, p_mt1_mt2,
    //	muobs, mu_tp1, mu_tp2, &t1, &t2 );
    return 0;
}

/*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!* To determine the number of time_0 N_t1, N_t2 that the particle meets the
!* two turn points mu_tp1, mu_tp2
!*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*/
void Get_mu_t1_t2_New(double p, double f12342, int mobseqmtp, double p_mt1_mt2,
                      double muobs, double mu_tp1, double mu_tp2, int *t1, int *t2)
{
    double p1_temp, p2_temp;
    int N_temp;
    if (mobseqmtp)
    {
        p1_temp = zero;
        p2_temp = p_mt1_mt2;
        *t1 = 0;
        *t2 = 0;
        N_temp = 0;
        if (muobs == mu_tp1)
        {
            do
            {
                if (p1_temp <= p && p <= p2_temp)
                    break;
                else
                {
                    N_temp = N_temp + 1;
                    p1_temp = p2_temp;
                    p2_temp = p2_temp + p_mt1_mt2;
                    *t1 = *t2;
                    *t2 = N_temp - *t1;
                }
            } while (true);
        }
        else if (muobs == mu_tp2)
        {
            do
            {
                if (p1_temp <= p && p <= p2_temp)
                    break;
                else
                {
                    N_temp = N_temp + 1;
                    p1_temp = p2_temp;
                    p2_temp = p2_temp + p_mt1_mt2;
                    *t2 = *t1;
                    *t1 = N_temp - *t2;
                }
            } while (true);
        }
    }
    else
    {
        p1_temp = zero;
        *t1 = 0;
        *t2 = 0;
        N_temp = 0;
        if (f12342 > zero)
        {
            p2_temp = PI2_p;
            do
            {
                if (p1_temp <= p && p <= p2_temp)
                    break;
                else
                {
                    N_temp = N_temp + 1;
                    p1_temp = p2_temp;
                    p2_temp = p2_temp + p_mt1_mt2;
                    *t1 = *t2;
                    *t2 = N_temp - *t1;
                }
            } while (true);
        }
        if (f12342 < zero)
        {
            p2_temp = PI1_p;
            do
            {
                if (p1_temp <= p && p <= p2_temp)
                    break;
                else
                {
                    N_temp = N_temp + 1;
                    p1_temp = p2_temp;
                    p2_temp = p2_temp + p_mt1_mt2;
                    *t2 = *t1;
                    *t1 = N_temp - *t2;
                }
            } while (true);
        }
    }
}

/*
!*
!*
!*     C VERSION:  Yang Xiao-lin    2022-12-15.
!*
!*/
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
    double mu_tp12 = sq(mu_tp1);
    double mu_tp2 = pt->mu_tp2;
    double mobseqmtp = pt->mobseqmtp;

    double pp_phi, pp_t;
    double p1_phi, p1_t;
    double p2_phi, p2_t;
    double tmu, u;

    *tm1 = 0;
    *tm2 = 0;
    if (pt->f1234[3] == zero && pt->f1234[2] == zero && fabs(muobs) == one)
    {
        *sign_pth = zero;
        *mucos = sign(one, muobs);
        *timet = zero; // this is because that mu==1 for ever
        *phit = zero;  // this is because that mu==1 for ever,this
        return 0;      // because that Theta_mu=-a^2(1-mu^2),
                       // so,mu must =+1 or -1 for ever.
    }
    if (muobs == zero && (fabs(lambda) < fabs(a_spin)) && q == zero)
    {
        *sign_pth = zero;
        *timet = zero;
        *phit = zero;
        *mucos = zero;
        return 0;
    }

    if (fabs(mu_tp1 - zero) < 1.e-11)
    {
        // photons are confined in the equatorial plane,
        // so the integrations about \theta are valished.
        *sign_pth = zero;
        *timet = zero;
        *phit = zero;
        *mucos = zero;
        *tm1 = 0;
        *tm2 = 0;
        return 0;
    }

    if (a_spin == zero)
    {
        *timet = zero;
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
    if (u <= zero)
        *sign_pth = -one;
    else
    {
        u = fmod(u, period_wp);
        if (u <= half_period_wp)
            *sign_pth = one;
        else
            *sign_pth = -one;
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
    if (lambda != zero)
    {
        cases_int = 2;
        weierstrass_int_J3(tobs, tmu, dd, del, -tplus,
                           b4, index_p4, fabs(pp), integ4, cases_int);
        weierstrass_int_J3(tobs, tmu, dd, del, -tminus,
                           b4, index_p4, fabs(pp), integ14, cases_int);
        // equation (72) in Yang & Wang (2012).
        pp_phi = lambda * (pp / (one - mu_tp12) +
                           integ4[2] * Wmup - integ14[2] * Wmum);
    }
    else
        pp_phi = zero;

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
    printf( " muobs = %40.35f  %40.35f  %40.35f \n ", muobs, one, muobs - one );*/

    /*************integration for p1 part*********************************/
    if (t1 == 0)
    {
        p1_phi = zero;
        p1_t = zero;
    }
    else
    {
        if (lambda != zero)
        {
            // if (PI1_phi == zero)
            // {
            cases_int = 2;
            weierstrass_int_J3(tobs, infinity, dd, del,
                               -tplus, b4, index_p4, PI0, integ4, cases_int);
            weierstrass_int_J3(tobs, infinity, dd, del,
                               -tminus, b4, index_p4, PI0, integ14, cases_int);
            // equation (72) in Yang & Wang (2012).
            double PI1_phi = lambda * (PI0 / (one - mu_tp12) +
                                       integ4[2] * Wmup - integ14[2] * Wmum);
            // }
            // equation (51) in Yang & Wang (2012).
            p1_phi = PI1_phi - pp_phi;
        }
        else
            p1_phi = zero;

        // if (PI1_time == zero)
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
        p2_phi = zero;
        p2_t = zero;
    }
    else
    {
        if (lambda != zero)
        {
            // if (PI2_phi == zero)
            // {
            cases_int = 2;
            weierstrass_int_J3(tp2, tobs, dd, del,
                               -tplus, b4, index_p4, PI2_p, integ4, cases_int);
            weierstrass_int_J3(tp2, tobs, dd, del,
                               -tminus, b4, index_p4, PI2_p, integ14, cases_int);
            // equation (72) in Yang & Wang (2013).
            double PI2_phi = lambda * (PI2_p / (one - mu_tp12) +
                                       integ4[2] * Wmup - integ14[2] * Wmum);
            // }
            // equation (51) in Yang & Wang (2013).
            p2_phi = PI2_phi + pp_phi;
        }
        else
            p2_phi = zero;

        // if (PI2_time == zero)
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
        if (pt->f1234[2] < zero)
        {
            *phit = pp_phi + two * (t1 * p1_phi + t2 * p2_phi);
            *timet = pp_t + two * (t1 * p1_t + t2 * p2_t);
            // printf( "time_theta3 = %f  %f %f \n ", pp_t, p1_t, p2_t );
        }
        if (pt->f1234[2] > zero)
        {
            *phit = -pp_phi + two * (t1 * p1_phi + t2 * p2_phi);
            *timet = -pp_t + two * (t1 * p1_t + t2 * p2_t);
            // printf( "time_theta4 = %f  %f %f \n ", pp_t, p1_t, p2_t );
        }
    }
    return 0;
}

/*
!*
!*
!*     C VERSION:  Yang Xiao-lin    2022-12-17.
!*
!*/
void Get_Integrals_For_Theta_Part(ptcl *pt, double p, double *phit, double *timet,
                                  double *mucos, double *sign_pth, int *tm1, int *tm2)
{
    Integration_Theta_part_Settings(pt);

    Get_Integrations_of_Theta_part(pt, p, phit, timet,
                                   mucos, sign_pth, tm1, tm2);
}
