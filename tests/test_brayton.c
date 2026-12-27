/* Brayton cycles: the simulated gas against the closed forms (S12 and S13 of
 * docs/theory/06-brayton-cycle.md). */
#include "../src/brayton.h"
#include "check.h"

#include <math.h>

enum { GASES = 3, RATIOS = 6, STEPS = 4000 };

static const double GAMMA[GASES] = {1.3, 1.4, 5.0 / 3}; /* burnt gas, air, helium */
static const double RATIO[RATIOS] = {1.5, 3, 6, 10, 20, 40};

static BraytonCycle make(double gamma, double ratio, double eta_c, double eta_t)
{
    return (BraytonCycle){1005, gamma, 300, 1700, ratio, eta_c, eta_t};
}

/* S12: the efficiency from the simulated works and heats, relative to the formula. */
static void test_brayton_ideal(void)
{
    double err = 0;
    int compared = 0;
    for (int i = 0; i < GASES * RATIOS; i++) {
        BraytonCycle c = make(GAMMA[i / RATIOS], RATIO[i % RATIOS], 1, 1);
        BraytonResult r;
        if (brayton_simulate(&c, STEPS, &r) == 0) {
            double want = 1 - pow(c.ratio, -(c.gamma - 1) / c.gamma);
            err = worse(err, fabs(r.efficiency / want - 1));
            err = worse(err, fabs(brayton_ideal_efficiency(c.gamma, c.ratio) / want - 1));
            compared++;
        }
    }
    CHECK(compared == GASES * RATIOS);
    CHECK_LE(err, 1e-8);
}

/* The error of the simulation falls with the fourth power of the step. */
static void test_brayton_order(void)
{
    BraytonCycle c = make(1.4, 6, 1, 1);
    double want = 1 - pow(6, -0.4 / 1.4), err[2] = {NAN, NAN};
    for (int k = 0; k < 2; k++) {
        BraytonResult r;
        if (brayton_simulate(&c, 100 << k, &r) == 0) {
            err[k] = fabs(r.efficiency - want);
        }
    }
    CHECK_REL(log2(err[0] / err[1]), 4, 0.05);
}

/* The efficiency of the ideal cycle does not depend on the temperatures or on c_p. */
static void test_brayton_temperatures(void)
{
    BraytonCycle c = make(1.4, 10, 1, 1);
    BraytonResult a = {0}, b = {0};
    CHECK(brayton_simulate(&c, STEPS, &a) == 0);
    c.t_inlet = 250;
    c.t_turbine = 900;
    c.cp = 2000;
    CHECK(brayton_simulate(&c, STEPS, &b) == 0);
    CHECK_REL(b.efficiency, a.efficiency, 1e-12);
    CHECK_REL(a.heat_in - a.heat_out, a.work_turbine - a.work_compressor, 1e-12);
}

/* S13: the net work with losses against the closed form, over the heat supplied. */
static void test_brayton_losses(void)
{
    double err = 0;
    int compared = 0, lower = 0;
    for (int i = 0; i < GASES * RATIOS; i++) {
        BraytonCycle c = make(GAMMA[i / RATIOS], RATIO[i % RATIOS], 0.8, 0.85);
        BraytonResult r;
        if (brayton_simulate(&c, STEPS, &r) != 0) {
            continue;
        }
        double rho = pow(c.ratio, (c.gamma - 1) / c.gamma);
        double net = c.cp * (0.85 * 1700 * (1 - 1 / rho) - 300 * (rho - 1) / 0.8);
        double heat = c.cp * (1700 - 300 - 300 * (rho - 1) / 0.8);
        err = worse(err, fabs(r.work_turbine - r.work_compressor - net) / heat);
        err = worse(err, fabs(r.efficiency - net / heat));
        lower += r.efficiency < 1 - 1 / rho;
        compared++;
    }
    /* helium at 40 : 1 leaves the compressor too hot */
    CHECK(compared == GASES * RATIOS - 1);
    CHECK(lower == compared);
    CHECK_LE(err, 1e-8);
}

/* S13: among simulated cycles around it, the best ratio has the most net work. */
static void test_brayton_best_ratio(void)
{
    static const double eta[2][2] = {{1, 1}, {0.8, 0.85}};
    for (int k = 0; k < 2; k++) {
        BraytonCycle c = make(1.4, 1, eta[k][0], eta[k][1]);
        double best = brayton_best_ratio(&c), top = -INFINITY, at = NAN;
        for (int i = 0; i <= 400; i++) { /* 0.8 to 1.2 of it, in steps of 0.001 */
            BraytonResult r;
            c.ratio = best * (0.8 + 0.001 * i);
            if (brayton_simulate(&c, 500, &r) == 0 && r.work_turbine - r.work_compressor > top) {
                top = r.work_turbine - r.work_compressor;
                at = c.ratio;
            }
        }
        CHECK_REL(at, best, 0.0015);
    }
}

static void test_brayton_refusals(void)
{
    BraytonCycle c = make(1.4, 10, 1, 1), bad = c;
    BraytonResult r;
    CHECK(brayton_simulate(&c, 10, &r) == 0 && brayton_simulate(&c, 0, &r) == -1);
    bad.gamma = 1;
    CHECK(brayton_simulate(&bad, 10, &r) == -1);
    bad = c;
    bad.ratio = 1;
    CHECK(brayton_simulate(&bad, 10, &r) == -1);
    bad = c;
    bad.eta_turbine = 1.1;
    CHECK(brayton_simulate(&bad, 10, &r) == -1 && isnan(brayton_best_ratio(&bad)));
    bad = c;
    bad.t_turbine = 500; /* the compressor alone reaches 579 K */
    CHECK(brayton_simulate(&bad, 10, &r) == -1);
    bad.t_turbine = 400;
    bad.eta_compressor = bad.eta_turbine = 0.8;
    CHECK(isnan(brayton_best_ratio(&bad)));
    CHECK(isnan(brayton_ideal_efficiency(1, 10)) && isnan(brayton_ideal_efficiency(1.4, 0.5)));
}

int main(void)
{
    RUN(test_brayton_ideal);
    RUN(test_brayton_order);
    RUN(test_brayton_temperatures);
    RUN(test_brayton_losses);
    RUN(test_brayton_best_ratio);
    RUN(test_brayton_refusals);
    CHECK_DONE();
}
