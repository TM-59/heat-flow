/* Heat exchangers by the effectiveness-NTU method and by the log mean temperature difference. */
#include "exchanger.h"

double hx_effectiveness(ExchangerKind kind, double ntu, double cr)
{
    (void)kind, (void)cr;
    return 0 * ntu;
}

double hx_duty_ntu(ExchangerKind kind, const Exchanger *x)
{
    (void)kind;
    return 0 * x->ua;
}

double hx_surface_rate(ExchangerKind kind, const Exchanger *x, double q)
{
    (void)kind, (void)x;
    return 0 * q;
}

double hx_duty_lmtd(ExchangerKind kind, const Exchanger *x)
{
    (void)kind;
    return 0 * x->ua;
}
