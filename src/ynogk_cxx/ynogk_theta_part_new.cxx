#include "particle.hxx"
#include <array>
#include <cmath>

std::array<double, 2> mutp_new(ptcl *th);
double gelf(double phi, double m);
void gscd(double u, double mc, double *s, double *c, double *d);

enum Sign
{
    Positive = 1,
    Zero = 0,
    Negative = -1,
};

constexpr Sign operator-(Sign s)
{
    return static_cast<Sign>(-s);
}

void Get_mu_t1_t2_New2(double p, double f12342, double p_mt1_mt2,
                       double muobs, double mu_tp1, double mu_tp2, double PI1_p, Sign sign_pmu, int *t1, int *t2)
{
    if (sign_pmu == Zero)
    {
        *t1 = *t2 = 0.0;
        return;
    }

    double p0 = (p - sign_pmu * PI1_p) / p_mt1_mt2 - 1.0;

    *t2 = std::ceil(0.5 * p);
    *t1 = std::ceil(0.5 * (p + sign_pmu));
}

class Poloidal
{
    static Sign get_sign_pmu(ptcl *th)
    {
        Sign sign_pmu;

        if (th->mu_tp1 <= th->mu_tp2)
        {
            sign_pmu = Zero;
        }
        else
        {
            if (th->f1234[2] > 0.0)
                sign_pmu = Negative;
            else if (th->f1234[2] < 0.0)
                sign_pmu = Positive;
            else
            {
                double ff12342 = th->muobs * (th->lam2 + th->q - th->a2 + 2.0 * th->a2 * th->muobs * th->muobs);
                if (ff12342 > 0.0)
                    sign_pmu = Negative;
                else if (ff12342 < 0.0)
                    sign_pmu = Positive;
                else
                    sign_pmu = Zero;
            }
        }

        return sign_pmu;
    }

    static double get_mu(ptcl *pt, double p, Sign sign_pmu, double mu_plus2, double mu_minus2)
    {
        double mu0 = pt->muobs;
        if (mu0 < 0.0)
        {
            mu0 = -mu0;
            sign_pmu = -sign_pmu;
        }

        double mc_theta = mu_minus2 / (mu_plus2 + mu_minus2);
        double m_theta = 1.0 - mc_theta;
        double mu_plus = std::sqrt(mu_plus2);
        double cn = mu0 / mu_plus;

        double psi = std::acos(mu0 / mu_plus);
        double G_theta_mu0 = gelf(psi, m_theta);
        double scd[3];
        double A = std::sqrt(pt->a2 * (mu_plus2 + mu_minus2));
        gscd(A * p - sign_pmu * G_theta_mu0, mc_theta, scd, scd + 1, scd + 2);
        double mucos = mu_plus * scd[1];

        if (mu0 < 0.0)
        {
            mucos = -mucos;
        }

        return mucos;
    }

    int Get_Integrations_of_Theta_part(ptcl *pt, double p, double *phit, double *timet,
                                       double *mucos, double *sign_pth, int *tm1, int *tm2)
    {
        if (pt->a2 <= 0.0)
        {
            return 1;
        }

        auto [mu_plus2, mu_minus2] = mutp_new(pt);
        Sign sign_pmu = get_sign_pmu(pt);

        if (sign_pmu == Zero)
        {
            *tm1 = 0;
            *tm2 = 0;
            *sign_pth = 0.0;
            *mucos = pt->muobs;
            *timet = 0.0;
            *phit = 0.0;
            return 0;
        }

        *mucos = get_mu(pt, p, sign_pmu, mu_plus2, mu_minus2);

        return 0;
    }
};
