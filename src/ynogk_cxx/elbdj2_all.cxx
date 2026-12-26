#include <array>
#include <cmath>
#include <variant>

extern "C"
{
    double serf(double y, double m);
    void serbd(double y, double m, double *b, double *d);
    double serj(double y, double n, double m);
    double uatan(double t, double h);
    double ceik(double mc);
    double ceib(double mc);
    double ceid(double mc);
    void celbdj(double nc, double mc, double *celb, double *celd, double *celj);
}

class EllipticIntegralBase
{
    template <int N>
    class InplaceVector
    {
        double data[N];

    public:
        static constexpr int capacity = N;
        int size = 0;

        double &operator[](int i)
        {
            return data[i];
        }

        const double &operator[](int i) const
        {
            return data[i];
        }

        const bool empty() const
        {
            return size == 0;
        }
    };

public:
    const double m;
    double ss;
    InplaceVector<11> yy;
    std::array<double, decltype(yy)::capacity - 1> cc, dd;
    InplaceVector<decltype(yy)::capacity - 1> sy;

    EllipticIntegralBase(double s, double m) : m(m)
    {
        constexpr double del = 0.01622;

        double y = s * s;
        yy[0] = y;

        if (y < del)
        {
            ss = s;
            yy.size = 1;
            return;
        }

        for (int i = 1; i < yy.capacity; ++i)
        {
            double c = std::sqrt(1.0 - y);
            double d = std::sqrt(1.0 - m * y);
            y = y / ((1.0 + c) * (1.0 + d));

            cc[i - 1] = c;
            dd[i - 1] = d;
            yy[i] = y;

            if (y < del)
            {
                ss = std::sqrt(y);
                yy.size = i + 1;
                return;
            }
        }

        ss = std::sqrt(y);
        yy.size = yy.capacity;
        return;
    }

    double elf()
    {
        int back = yy.size - 1;
        double f = ss * serf(yy[back], m);
        return std::ldexp(f, back);
    }

    double elb()
    {
        double b, d;
        serbd(yy[yy.size - 1], m, &b, &d);
        b = ss * b;

        if (sy.empty())
        {
            sy.size = yy.size - 1;
            for (int k = yy.size - 2; k >= 0; --k)
            {
                sy[k] = std::sqrt(yy[k]) * yy[k + 1];
            }
        }

        for (int k = yy.size - 2; k >= 0; --k)
        {
            b = b * 2.0 - sy[k];
        }

        return b;
    }

    double eld()
    {
        double b, d;
        double y = yy[yy.size - 1];
        serbd(y, m, &b, &d);
        d = ss * y * d;

        if (sy.empty())
        {
            sy.size = yy.size - 1;
            for (int k = yy.size - 2; k >= 0; --k)
            {
                sy[k] = std::sqrt(yy[k]) * yy[k + 1];
            }
        }

        for (int k = yy.size - 2; k >= 0; --k)
        {
            d = d * 2.0 + sy[k];
        }

        return b;
    }

    double elj(double n)
    {
        double h = n * (1.0 - n) * (n - m);
        double j = ss * serj(yy[yy.size - 1], n, m);

        if (sy.empty())
        {
            sy.size = yy.size - 1;
            for (int k = yy.size - 2; k >= 0; --k)
            {
                sy[k] = std::sqrt(yy[k]) * yy[k + 1];
            }
        }

        for (int k = yy.size - 2; k >= 0; --k)
        {
            double t = sy[k] / (1.0 - n * (yy[k] - yy[k + 1] * cc[k] * dd[k]));
            j = j * 2.0 + uatan(t, h);
        }

        return j;
    }
};

template <typename T>
struct EllipticBase
{
    double elf()
    {
        return std::visit([](auto &&v)
                          { return v.elf(); }, static_cast<T *>(this)->elliptic);
    }
    double elb()
    {
        return std::visit([](auto &&v)
                          { return v.elb(); }, static_cast<T *>(this)->elliptic);
    }
    double eld()
    {
        return std::visit([](auto &&v)
                          { return v.eld(); }, static_cast<T *>(this)->elliptic);
    }
    double elj(double n)
    {
        return std::visit([&](auto &&v)
                          { return v.elj(n); }, static_cast<T *>(this)->elliptic);
    }

protected:
    EllipticBase() = default;
};

class EllipticIntegral : public EllipticBase<EllipticIntegral>
{
    class EllipticIntegralCd : public EllipticIntegralBase
    {
        double mc, sz;

        EllipticIntegralBase make_variant(double s, double c, double m)
        {
            mc = 1.0 - m;
            double x = c * c;
            double d2 = mc + m * x;
            double z = c / sqrt(d2);
            sz = z * s;
            return EllipticIntegralBase(z, m);
        }

    public:
        EllipticIntegralCd(double s, double c, double m)
            : EllipticIntegralBase(make_variant(s, c, m)) {}

        double elf()
        {
            return ceik(mc) - EllipticIntegralBase::elf();
        }

        double elb()
        {
            double b = EllipticIntegralBase::elb();
            return ceib(mc) - (b - sz);
        }

        double eld()
        {
            double d = EllipticIntegralBase::eld();
            return ceid(mc) - (d + sz);
        }

        double elj(double n)
        {
            double nc = 1.0 - n;
            double h = n * nc * (n - m);
            double t = sz / nc;

            double bc, dc, jc;
            celbdj(nc, mc, &bc, &dc, &jc);

            double j = EllipticIntegralBase::elj(n);
            return jc - (j + uatan(t, h));
        }
    };

    std::variant<EllipticIntegralBase, EllipticIntegralCd> elliptic;

public:
    EllipticIntegral(double s, double c, double m)
        : elliptic(s * s < 0.9 ? EllipticIntegralBase(s, m) : EllipticIntegralCd(s, c, m)) {}
};

template <typename T>
class NegativeSn : public T
{
public:
    NegativeSn(double s, double c, double m)
        : T(-s, c, m) {}

    double elf()
    {
        return -T::elf();
    }

    double elb()
    {
        return -T::elb();
    }

    double eld()
    {
        return -T::eld();
    }

    double elj(double n)
    {
        return -T::elj(n);
    }
};

template <typename T>
class NegativeCn : public T
{
public:
    double mc;

    NegativeCn(double s, double c, double m)
        : T(s, -c, m), mc(1.0 - m) {}

    double elf()
    {
        return 2.0 * ceik(mc) - T::elf();
    }

    double elb()
    {
        return 2.0 * ceib(mc) - T::elb();
    }

    double eld()
    {
        return 2.0 * ceid(mc) - T::eld();
    }

    double elj(double n)
    {
        double nc = 1.0 - n;
        double bc, dc, jc;
        celbdj(nc, mc, &bc, &dc, &jc);

        return 2.0 * jc - T::elj(n);
    }
};

template <typename T>
class IfNegativeCn : public EllipticBase<IfNegativeCn<T>>
{
    std::variant<T, NegativeCn<T>> elliptic;

public:
    IfNegativeCn(double s, double c, double m)
        : elliptic(c >= 0.0 ? T(s, c, m) : NegativeCn<T>(s, c, m)) {}
};

template <typename T>
class IfNegativeSn : public EllipticBase<IfNegativeSn<T>>
{
    std::variant<T, NegativeSn<T>> elliptic;

public:
    IfNegativeSn(double s, double c, double m)
        : elliptic(s >= 0.0 ? T(s, c, m) : NegativeSn<T>(s, c, m)) {}
};

template <typename T>
class IfNegativeSnCn : public EllipticBase<IfNegativeSnCn<T>>
{
    std::variant<T, NegativeCn<T>, NegativeSn<T>, NegativeSn<NegativeCn<T>>> elliptic;

    static decltype(elliptic) make_variant(double s, double c, double m)
    {
        if (s >= 0.0)
        {
            if (c >= 0.0)
                return T(s, c, m);
            else
                return NegativeCn<T>(s, c, m);
        }
        else
        {
            if (c >= 0.0)
                return NegativeSn<T>(s, c, m);
            else
                return NegativeSn<NegativeCn<T>>(s, c, m);
        }
    }

public:
    IfNegativeSnCn(double s, double c, double m)
        : elliptic(make_variant(s, c, m)) {}
};

template <typename T>
class NegativeM : public T
{
    double m, mc, k, kc, sz;

    T make_variant(double s, double c, double m)
    {
        mc = 1.0 - m;
        double x = c * c;
        double d2 = mc + m * x;
        double t2 = (1.0 - x) / d2;

        c = c / std::sqrt(d2);
        double y = mc * t2;
        s = std::sqrt(y);
        m = -m / mc;

        k = std::sqrt(m);
        kc = std::sqrt(1.0 - m);
        sz = std::sqrt(y * (1.0 - y) / (1.0 - m * y));

        return T(s, c, m);
    }

    NegativeM(double s, double c, double m)
        : T(make_variant(s, c, m)), m(m) {}

    double elf()
    {
        return kc * T::elf();
    }

    double elb()
    {
        return kc * (T::eld() + sz);
    }

    double eld()
    {
        return kc * (T::elb() - sz);
    }

    double elj(double n)
    {
        n = (n - m) / mc;
        return k * k * k * T::elj(n);
    }
};

template <typename T>
class NegativeMc : public T
{
    double m, k;

    T make_variant(double s, double c, double m)
    {
        double mc = 1.0 - m;
        double x = c * c;
        double d2 = mc + m * x;

        s = s * std::sqrt(m);
        c = std::sqrt(d2);
        m = 1.0 / m;

        k = std::sqrt(m);

        return T(s, c, m);
    }

    NegativeMc(double s, double c, double m)
        : T(make_variant(s, c, m)), m(m) {}

    double elf()
    {
        return k * T::elf();
    }

    double elb()
    {
        return k * (T::elb() + (1.0 - m) * T::eld());
    }

    double eld()
    {
        return k * k * k * T::eld();
    }

    double elj(double n)
    {
        n = n / m;
        return k * k * k * T::elj(n);
    }
};

// class EllipticIntegral : public EllipticIntegralBase
// {
// public:
//     double elj(double n)
//     {
//         double mc = 1.0 - m;
//         double ncR = 1.0 / (1.0 - n);
//         double n2 = (m - n) * ncR;
//         double j = mc * ncR * EllipticIntegralBase::elj(n2);

//         double y = yy[0];
//         double t2 = std::sqrt(y * (1.0 - y) / (1 - m * y));
//         double h2 = -n * n2;

//         return (elf() - uatan(t2, h2) - j) * ncR;
//     }
// };

class EllipticBase2
{
    int size;
    int state = 0;

public:
    const double m;

private:
    double ss;
    double yy[11];
    double sy[10], cc[10], dd[10], ycd[10];

public:
    EllipticBase2(double y, double m) : state(0), m(m)
    {
        constexpr double del = 0.01622;

        yy[0] = y;

        for (int i = 0; i < 10; ++i)
        {
            if (y < del)
            {
                ss = std::sqrt(y);
                size = i;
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
        size = 10;
        return;
    }

    double elf()
    {
        double f = ss * serf(yy[size], m);
        return std::ldexp(f, size);
    }

    double elb()
    {
        double b, d;
        serbd(yy[size], m, &b, &d);
        b = ss * b;

        if (state == 0)
        {
            for (int i = size - 1; i >= 0; --i)
            {
                sy[i] = std::sqrt(yy[i]) * yy[i + 1];
            }

            state = 1;
        }

        for (int i = size - 1; i >= 0; --i)
        {
            b = 2.0 * b - sy[i];
        }

        return b;
    }

    double elj(double n)
    {
        double h = n * (1.0 - n) * (n - m);
        double j = ss * serj(yy[size], n, m);

        switch (state)
        {
        case 0:
            for (int i = size - 1; i >= 0; --i)
            {
                sy[i] = std::sqrt(yy[i]) * yy[i + 1];
            }
        case 1:
            for (int i = size - 1; i >= 0; --i)
            {
                ycd[i] = yy[i] - yy[i + 1] * cc[i] * dd[i];
            }
            state = 2;
        }

        for (int i = size - 1; i >= 0; --i)
        {
            double t = sy[i] / (1.0 - n * ycd[i]);
            j = 2.0 * j + uatan(t, h);
        }

        return j;
    }
};

class Elliptic2
{
    const double mc;
    double scalf = 1.0;
    double scalk = 0.0;
    double scalc = 0.0;
    EllipticBase2 elliptic;

public:
    EllipticBase2 make_elliptic(double s, double c)
    {
        double m = 1.0 - mc;

        if (s * s < 0.9)
            return EllipticBase2(s * s, m);
        else
        {
            scalf = -1.0;
            scalk = 1.0;
            double x = c * c;
            double d2 = mc + m * x;
            scalc = c * s / std::sqrt(d2);
            return EllipticBase2(x / d2, m);
        }
    }

    Elliptic2(double s, double c, double mc)
        : mc(mc), elliptic(make_elliptic(s, c)) {}

    double elf()
    {
        return scalf * elliptic.elf() + scalk * ceik(mc);
    }

    double elb()
    {
        return scalf * elliptic.elb() + scalk * ceib(mc) + scalc;
    }

    double elj(double n)
    {
        double nc = 1.0 - n;
        double h = n * nc * (n - elliptic.m);
        double t = scalc / nc;

        double bc, dc, jc;
        celbdj(nc, mc, &bc, &dc, &jc);

        return scalf * elliptic.elj(n) + scalk * (jc - uatan(t, h));
    }
};
