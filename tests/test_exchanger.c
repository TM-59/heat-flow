/* Heat exchangers: the two methods against each other, against the differential equations of the
 * streams and against limits (S08 and S09 of docs/theory/04-heat-exchangers.md). */
#include "../src/exchanger.h"
#include "check.h"

#include <math.h>

enum { NTUS = 6, RATIOS = 6, STEPS = 2000 };

static const double NTU[NTUS] = {0.1, 0.5, 1, 2, 3, 5};
static const double CR[RATIOS] = {0.05, 0.25, 0.5, 0.9, 0.999, 1};

/* Water against oil between 90 and 15 degrees C; the hot stream has C_min unless swapped. */
static Exchanger make(double ntu, double cr, int swapped)
{
    const double least = 800, most = least / cr;
    return (Exchanger){swapped ? most : least, swapped ? least : most, ntu * least, 90, 15};
}

/* S09: the heat rates of the two methods, relative to each other. */
static void test_hx_methods_agree(void)
{
    double err = 0;
    int compared = 0;
    for (int k = 0; k < HX_KINDS; k++) {
        for (int c = 0; c < 2 * NTUS * RATIOS; c++) {
            Exchanger x = make(NTU[c / 2 % NTUS], CR[c / 2 / NTUS], c % 2);
            double a = hx_duty_ntu((ExchangerKind)k, &x), b = hx_duty_lmtd((ExchangerKind)k, &x);
            err = worse(err, fabs(a / b - 1));
            compared += a > 0 && b > 0;
        }
    }
    CHECK(compared == 216);
    CHECK_LE(err, 1e-9);
}

/* S08: dT_h/dA = -U (T_h - T_c) / C_h and dT_c/dA = +-U (T_h - T_c) / C_c, integrated from the hot
 * inlet with the outlets of the heat rate, end on the other known temperature. */
static void test_hx_streams(void)
{
    double err = 0;
    int compared = 0;
    for (int k = HX_PARALLEL; k <= HX_COUNTER; k++) {
        const double sign = k == HX_PARALLEL ? 1 : -1;
        for (int c = 0; c < NTUS * RATIOS; c++) {
            Exchanger x = make(NTU[c % NTUS], CR[c / NTUS], 0);
            double q = hx_duty_ntu((ExchangerKind)k, &x);
            double hot = x.t_hot, cold = k == HX_PARALLEL ? x.t_cold : x.t_cold + q / x.c_cold;
            const double h = x.ua / STEPS;
            for (int i = 0; i < STEPS; i++) { /* fourth-order Runge-Kutta on the difference */
                double d[4], at = hot - cold, rate = -1 / x.c_hot - sign / x.c_cold;
                d[0] = at;
                d[1] = at + 0.5 * h * rate * d[0];
                d[2] = at + 0.5 * h * rate * d[1];
                d[3] = at + h * rate * d[2];
                double moved = h * (d[0] + 2 * d[1] + 2 * d[2] + d[3]) / 6;
                hot -= moved / x.c_hot;
                cold += sign * moved / x.c_cold;
            }
            double want = k == HX_PARALLEL ? x.t_cold + q / x.c_cold : x.t_cold;
            err = worse(err, fabs(cold - want) / 75);
            err = worse(err, fabs(hot - (x.t_hot - q / x.c_hot)) / 75);
            compared += q > 0;
        }
    }
    CHECK(compared == 72);
    CHECK_LE(err, 1e-9);
}

/* S08: limits that need no table. */
static void test_hx_limits(void)
{
    double alike = 0;
    int compared = 0, order = 0;
    for (int n = 0; n < NTUS; n++) {
        double e = 1 - exp(-NTU[n]);
        for (int k = 0; k < HX_KINDS; k++) { /* a stream that boils or condenses: cr = 0 */
            alike = worse(alike, fabs(hx_effectiveness((ExchangerKind)k, NTU[n], 0) / e - 1));
        }
        for (int c = 0; c < RATIOS; c++) {
            double p = hx_effectiveness(HX_PARALLEL, NTU[n], CR[c]);
            double s = hx_effectiveness(HX_SHELL_TUBE, NTU[n], CR[c]);
            double o = hx_effectiveness(HX_COUNTER, NTU[n], CR[c]);
            order += p < s && s < o && o < e;
            compared++;
        }
    }
    CHECK_LE(alike, 1e-12);
    CHECK(order == compared && compared == 36);
    CHECK_REL(hx_effectiveness(HX_COUNTER, 3, 1), 0.75, 1e-12);
    CHECK_REL(hx_effectiveness(HX_COUNTER, 3, 1 - 1e-9), 0.75, 1e-8);
    CHECK_REL(hx_effectiveness(HX_PARALLEL, 100, 0.5), 1 / 1.5, 1e-12);
    CHECK_REL(hx_effectiveness(HX_COUNTER, 100, 0.5), 1, 1e-12);
    CHECK_REL(hx_effectiveness(HX_SHELL_TUBE, 100, 1), 2 / (2 + sqrt(2)), 1e-12);
}

static void test_hx_refusals(void)
{
    Exchanger x = make(1, 0.5, 0), bad = x, still = x;
    CHECK(isnan(hx_effectiveness(HX_COUNTER, -1, 0.5)) && isnan(hx_effectiveness(HX_COUNTER, 1, 1.1)));
    CHECK(isnan(hx_effectiveness(HX_KINDS, 1, 0.5)) && hx_effectiveness(HX_COUNTER, 0, 0.5) == 0);
    bad.c_hot = 0;
    CHECK(isnan(hx_duty_ntu(HX_COUNTER, &bad)) && isnan(hx_duty_lmtd(HX_COUNTER, &bad)));
    bad = x;
    bad.t_cold = 100;
    CHECK(isnan(hx_duty_ntu(HX_COUNTER, &bad)) && isnan(hx_duty_lmtd(HX_COUNTER, &bad)));
    CHECK(isnan(hx_surface_rate(HX_COUNTER, &x, -1)) && isnan(hx_surface_rate(HX_COUNTER, &x, 60001)));
    CHECK_REL(hx_surface_rate(HX_COUNTER, &x, 0), 800 * 75, 1e-12);
    still.t_cold = still.t_hot;
    CHECK(hx_duty_ntu(HX_COUNTER, &still) == 0 && hx_duty_lmtd(HX_COUNTER, &still) == 0);
}

int main(void)
{
    RUN(test_hx_methods_agree);
    RUN(test_hx_streams);
    RUN(test_hx_limits);
    RUN(test_hx_refusals);
    CHECK_DONE();
}
