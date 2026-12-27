/* The gas turbine cycle of Brayton with an ideal gas of constant specific heats. */
#include "brayton.h"

#include <math.h>

static int positive(double v)
{
    return isfinite(v) && v > 0;
}

static int valid(const BraytonCycle *c)
{
    return c && positive(c->cp) && isfinite(c->gamma) && c->gamma > 1 && positive(c->t_inlet) &&
           positive(c->t_turbine) && c->eta_compressor > 0 && c->eta_compressor <= 1 &&
           c->eta_turbine > 0 && c->eta_turbine <= 1;
}

/* The temperature after a change of the pressure without loss: dT/dp = k T / p, k = R / c_p. */
static double isentropic(double t, double from, double to, double k, int steps)
{
    const double h = (to - from) / steps;
    for (int i = 0; i < steps; i++) {
        double p = from + i * h;
        double a = k * t / p;
        double b = k * (t + 0.5 * h * a) / (p + 0.5 * h);
        double c = k * (t + 0.5 * h * b) / (p + 0.5 * h);
        double d = k * (t + h * c) / (p + h);
        t += h * (a + 2 * b + 2 * c + d) / 6;
    }
    return t;
}

int brayton_simulate(const BraytonCycle *cycle, int steps, BraytonResult *result)
{
    if (!valid(cycle) || !result || steps < 1 || !(isfinite(cycle->ratio) && cycle->ratio > 1)) {
        return -1;
    }
    const double k = (cycle->gamma - 1) / cycle->gamma, cp = cycle->cp;
    const double t1 = cycle->t_inlet, t3 = cycle->t_turbine;
    double t2 = t1 + (isentropic(t1, 1, cycle->ratio, k, steps) - t1) / cycle->eta_compressor;
    double t4 = t3 - (t3 - isentropic(t3, cycle->ratio, 1, k, steps)) * cycle->eta_turbine;
    if (!(t3 > t2)) {
        return -1;
    }
    *result = (BraytonResult){{t1, t2, t3, t4}, cp * (t2 - t1), cp * (t3 - t4), cp * (t3 - t2), cp * (t4 - t1), 0};
    result->efficiency = (result->work_turbine - result->work_compressor) / result->heat_in;
    return 0;
}

double brayton_ideal_efficiency(double gamma, double ratio)
{
    if (!(isfinite(gamma) && gamma > 1) || !(isfinite(ratio) && ratio >= 1)) {
        return NAN;
    }
    return -expm1(-(gamma - 1) / gamma * log(ratio));
}

double brayton_best_ratio(const BraytonCycle *cycle)
{
    if (!valid(cycle)) {
        return NAN;
    }
    double x = cycle->eta_compressor * cycle->eta_turbine * cycle->t_turbine / cycle->t_inlet;
    return x > 1 ? pow(x, 0.5 * cycle->gamma / (cycle->gamma - 1)) : NAN;
}
