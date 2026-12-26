#include "particle.hxx"
#include <array>
#include <cmath>
#include <tuple>
#include <vector>

std::pair<double, double> mutp(ptcl &pt);
void gscd(double u, double mc, double *s, double *c, double *d);
void elbdj2(double phi, double phic, double n, double mc, double *b, double *d, double *j);
void celbdj(double nc, double mc, double *celb, double *celd, double *celj);
double serj(double y, double n, double m);
double uatan(double t, double h);
void serbd(double y, double m, double *b, double *d);

void gelbdj2(double psi0, double nc_theta, double mc_theta, double *elb0, double *eld0, double *elj0);
class Sign
{
    double val;

public:
    static constexpr double Positive = 1.0;
    static constexpr double Zero = 0.0;
    static constexpr double Negative = -1.0;

    constexpr Sign(double v) : val(v) {}
    constexpr Sign() : val() {}

    constexpr operator double() const
    {
        return val;
    }
};

void Get_mu_t1_t2(double p, double mu0, double A, double p_mt1_mt2, double PI1_p, Sign sign_pmu, int *t1, int *t2)
{
    if (sign_pmu == Sign::Zero)
    {
        *t1 = *t2 = 0.0;
        return;
    }

    if (mu0 < 0.0)
    {
        sign_pmu = -sign_pmu;
    }

    double p0 = (A * p - sign_pmu * PI1_p) / p_mt1_mt2 - 1.0;

    *t2 = std::ceil(0.5 * p);
    *t1 = std::ceil(0.5 * (p + sign_pmu));

    if (mu0 < 0.0)
    {
        std::swap(*t1, *t2);
    }
}

Sign Get_sign_ptheta(const ptcl &pt)
{
    if (pt.mu_tp1 > pt.mu_tp2)
    {
        if (pt.f1234[2] > 0.0)
        {
            return Sign::Positive;
        }
        else if (pt.f1234[2] < 0.0)
        {
            return Sign::Negative;
        }
        else
        {
            double ff12342 = pt.muobs * (pt.lam2 + pt.q - pt.a2 + 2.0 * pt.a2 * pt.mu2);

            if (ff12342 > 0.0)
            {
                return Sign::Positive;
            }
            else if (ff12342 < 0.0)
            {
                return Sign::Negative;
            }
            else
            {
                return Sign::Zero;
            }
        }
    }
    else
    {
        return Sign::Zero;
    }
}
double serf(double y, double m);

class asn
{
    int size;
    const double m;
    double ss;
    double yy[11];
    double cc[10], dd[10];
    double val;

public:
    asn(double y, double m) : m(m)
    {
        constexpr double del = 0.01622;

        yy[0] = y;

        for (int i = 0; i < 10; ++i)
        {
            if (y < del)
            {
                ss = std::sqrt(y);
                size = i + 1;
                val = std::ldexp(ss * serf(y, m), i);
                return;
            }

            double c = std::sqrt(1.0 - y);
            double d = std::sqrt(1.0 - m * y);
            y = y / ((1.0 + c) * (1.0 + d));

            cc[i] = c;
            dd[i] = d;
            yy[i + 1] = y;
        }

        ss = std::sqrt(y);
        size = 11;
        val = std::ldexp(ss * serf(y, m), 10);
        return;
    }

    constexpr operator double() const
    {
        return val;
    }
};

double ceik(double mc);

class elf
{
public:
    std::vector<asn> data;
    const double mc;
    double val;

    elf(double s, double c, double m) : mc(1.0 - m)
    {
        double y = s * s;

        if (y < 0.9)
        {
            data.emplace_back(y, m);
            val = data[0];
            return;
        }

        double x = c * c;
        double d2 = mc + m * x;
        double z = c / sqrt(d2);

        data.emplace_back(z, m);
        val = ceik(mc) - data[0];
    }

    constexpr operator double() const
    {
        return val;
    }
};

class gelf
{
public:
    std::vector<elf> data;
    double val;

    gelf(double s, double c, double mc)
    {
        double m = 1.0 - mc;
        if (mc >= 0.0)
        {
            if (c >= 0.0)
            {
                data.emplace_back(s, c, m);
                val = data[0];
            }
            else
            {
                data.emplace_back(s, -c, m);
                val = 2.0 * ceik(data[0].mc) - data[0];
            }
        }
        else
        {
            double k = std::sqrt(m);
            double x = c * c;
            double d2 = mc + m * x;
            c = std::sqrt(d2);
            s = s * k;
            data.emplace_back(s, c, 1.0 / m);
            val = data[0] / k;
        }
    }

    constexpr operator double() const
    {
        return val;
    }
};

class Poloidal
{
    double A, G_theta_mu0, m_theta, mc_theta, mu_plus2, mu_minus2;
    Sign sign_ptheta;
    ptcl &pt;

    // psi in [0, pi]; m_theta in [0, +inf); n_theta in (-inf, 0].

    Poloidal(ptcl &pt) : pt(pt)
    {
        std::tie(mu_plus2, mu_minus2) = mutp(pt);
        mc_theta = mu_minus2 / (mu_plus2 + mu_minus2);
        m_theta = 1.0 - mc_theta;
        A = std::sqrt(pt.a2 * (mu_plus2 + mu_minus2));
        sign_ptheta = Get_sign_ptheta(pt);
    }

    double mucos(double p)
    {
        double mu0 = pt.muobs;
        if (pt.muobs < 0.0)
        {
            mu0 = -mu0;
            sign_ptheta = -sign_ptheta;
        }

        double mu_plus = std::sqrt(mu_plus2);

        double cn = mu0 / mu_plus;
        double sn = std::sqrt(1.0 - cn * cn);
        // double psi = std::acos(mu0 / mu_plus);
        this->G_theta_mu0 = gelf(sn, cn, mc_theta);
        double scd[3];
        gscd(A * p + sign_ptheta * G_theta_mu0, mc_theta, scd, scd + 1, scd + 2);
        double mucos = mu_plus * scd[1];

        if (pt.muobs < 0.0)
        {
            mucos = -mucos;
        }

        return mucos;
    }

    int Get_Integrations_of_Theta_part(ptcl *pt, double p, double *phit, double *timet,
                                       double *mucos, Sign *sign_pth, int *tm1, int *tm2)
    {
        if (pt->a2 <= 0.0)
        {
            return 1;
        }

        if (sign_ptheta == Sign::Zero)
        {
            *tm1 = 0;
            *tm2 = 0;
            *sign_pth = 0.0;
            *mucos = pt->muobs;
            *timet = 0.0;
            *phit = 0.0;
            return 0;
        }

        *mucos = this->mucos(p);

        double mu_plus = std::sqrt(mu_plus2);
        double psi2 = std::acos(pt->mu_tp2 / mu_plus);
        double p_mt1_mt2 = gelf(psi2, m_theta);
        Get_mu_t1_t2(p, pt->muobs, this->A, p_mt1_mt2, this->G_theta_mu0, sign_ptheta, tm1, tm2);

        double n_theta = mu_plus2 / (mu_plus2 - 1.0);

        double psi = std::acos(*mucos / mu_plus);
        double elb, eld, elj;
        gelbdj2(psi, 1.0 - n_theta, mc_theta, &elb, &eld, &elj);
        double G_theta_mu = elb + eld;
        double G_phi_mu = (G_theta_mu + n_theta * elj) / (1.0 - mu_plus2);
        double G_t_mu = mu_plus2 * elb;

        double psi0 = std::acos(pt->muobs / mu_plus);
        double elb0, eld0, elj0;
        gelbdj2(psi0, 1.0 - n_theta, mc_theta, &elb0, &eld0, &elj0);
        double G_theta_mu0 = elb0 + eld0;
        double G_phi_mu0 = (G_theta_mu0 + n_theta * elj0) / (1.0 - mu_plus2);
        double G_t_mu0 = mu_plus2 * elb0;

        double elb2, eld2, elj2;
        gelbdj2(psi2, 1.0 - n_theta, mc_theta, &elb2, &eld2, &elj2);
        double G_theta_mu2 = elb2 + eld2;
        double G_phi_mu2 = (G_theta_mu2 + n_theta * elj2) / (1.0 - mu_plus2);
        double G_t_mu2 = mu_plus2 * elb2;

        *phit = (sign_ptheta + 2.0 * *tm1 - 2.0 * *tm2) * G_phi_mu - sign_ptheta * G_phi_mu0 + 2.0 * *tm2 * G_phi_mu2;
        *timet = (sign_ptheta + 2.0 * *tm1 - 2.0 * *tm2) * G_t_mu - sign_ptheta * G_t_mu0 + 2.0 * *tm2 * G_t_mu2;

        *sign_pth = sign_ptheta + 2.0 * *tm1 - 2.0 * *tm2;

        return 0;
    }
};

class PoloidalZero
{
    int Get_Integrations_of_Theta_part(ptcl *pt, double p, double *phit, double *timet, double *mucos, double *sign_pth, int *tm1, int *tm2)
    {
        double A = std::sqrt(pt->q + pt->lam2);
        // double mu_plus2 = pt->q / (pt->q + pt->lam2);
        double s = std::sin(A * p);
        double c = std::cos(A * p);

        auto [mu_plus2, mu_minus2] = mutp(*pt);
        Sign sign_pmu = -Get_sign_ptheta(*pt);
        *mucos = pt->muobs * c + sign_pmu * std::sqrt(mu_plus2 - pt->muobs * pt->muobs) * s;
        return 0;
    }
};
