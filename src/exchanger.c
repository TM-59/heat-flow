/* Heat exchangers by the effectiveness-NTU method and by the log mean temperature difference. */
#include "exchanger.h"

#include <math.h>

static int positive(double v)
{
    return isfinite(v) && v > 0;
}

static int known(ExchangerKind kind)
{
    return (int)kind >= 0 && kind < HX_KINDS;
}

static int valid(const Exchanger *x)
{
    return x && positive(x->c_hot) && positive(x->c_cold) && positive(x->ua) && isfinite(x->t_hot) &&
           isfinite(x->t_cold) && x->t_hot >= x->t_cold;
}

double hx_effectiveness(ExchangerKind kind, double ntu, double cr)
{
    if (!known(kind) || !isfinite(ntu) || ntu < 0 || !(cr >= 0 && cr <= 1)) {
        return NAN;
    }
    if (ntu == 0) {
        return 0;
    }
    if (kind == HX_PARALLEL) {
        return -expm1(-ntu * (1 + cr)) / (1 + cr);
    }
    if (kind == HX_COUNTER) {
        /* (1 - e) / (1 - cr e) with e = exp(-ntu (1 - cr)); both parts vanish for cr = 1. */
        double gain = cr < 1 ? -expm1(-ntu * (1 - cr)) / (1 - cr) : ntu;
        return gain / (1 + cr * gain);
    }
    double d = sqrt(1 + cr * cr);
    return 2 / (1 + cr + d / tanh(0.5 * ntu * d));
}

double hx_duty_ntu(ExchangerKind kind, const Exchanger *x)
{
    if (!valid(x)) {
        return NAN;
    }
    double least = fmin(x->c_hot, x->c_cold), most = fmax(x->c_hot, x->c_cold);
    return hx_effectiveness(kind, x->ua / least, least / most) * least * (x->t_hot - x->t_cold);
}

/* (a - b) / ln(a / b) for a, b >= 0, by the inverse hyperbolic tangent when they are close. */
static double log_mean(double a, double b)
{
    if (a <= 0 || b <= 0) {
        return 0;
    }
    double r = (a - b) / (a + b);
    if (r == 0) {
        return a;
    }
    return (a - b) / (fabs(r) < 0.5 ? 2 * atanh(r) : log(a / b));
}

/* The correction of Bowman, Mueller and Nagle; 0 where no surface suffices. */
static double shell_correction(double p, double r)
{
    double s = sqrt(r * r + 1), last = 2 - p * (r + 1 + s);
    if (last <= 0 || p * r >= 1) {
        return 0;
    }
    if (p == 0) {
        return 1;
    }
    double first = r == 1 ? p / (1 - p) : log1p(p * (r - 1) / (1 - p * r)) / (r - 1);
    return s * first / log1p(2 * p * s / last);
}

double hx_surface_rate(ExchangerKind kind, const Exchanger *x, double q)
{
    if (!known(kind) || !valid(x)) {
        return NAN;
    }
    double across = x->t_hot - x->t_cold;
    if (!(q >= 0 && q <= fmin(x->c_hot, x->c_cold) * across)) {
        return NAN;
    }
    double hot = q / x->c_hot, cold = q / x->c_cold; /* the changes of the two temperatures */
    if (kind == HX_PARALLEL) {
        return x->ua * log_mean(across, across - hot - cold);
    }
    double f = kind == HX_SHELL_TUBE && q > 0 ? shell_correction(cold / across, x->c_cold / x->c_hot) : 1;
    return x->ua * f * log_mean(across - cold, across - hot);
}

double hx_duty_lmtd(ExchangerKind kind, const Exchanger *x)
{
    if (!known(kind) || !valid(x)) {
        return NAN;
    }
    /* The surface transfers less the more the outlets have approached each other. */
    double lo = 0, hi = fmin(x->c_hot, x->c_cold) * (x->t_hot - x->t_cold);
    for (int i = 0; i < 200; i++) {
        double mid = 0.5 * (lo + hi);
        *(hx_surface_rate(kind, x, mid) > mid ? &lo : &hi) = mid;
    }
    return 0.5 * (lo + hi);
}
