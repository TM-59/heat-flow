/* Rankine cycles against worked examples of the textbooks (S10 and S11 of
 * docs/theory/05-rankine-cycle.md). */
#include "../src/rankine.h"
#include "check.h"

#include <math.h>

enum { EXAMPLES = 6 };

/* Boiler and condenser pressure (kPa), turbine inlet (degrees C, 0 = saturated), isentropic
 * efficiency of turbine and pump, printed thermal efficiency (three digits). */
static const struct {
    const char *source;
    double boiler, condenser, inlet, eta, printed;
} EXAMPLE[EXAMPLES] = {
    {"Cengel and Boles, example 10-1", 3000, 75, 350, 1, 0.260},
    {"Cengel and Boles, example 10-3a", 3000, 10, 350, 1, 0.334},
    {"Cengel and Boles, example 10-3b", 3000, 10, 600, 1, 0.373},
    {"Cengel and Boles, example 10-3c", 15000, 10, 600, 1, 0.430},
    {"Moran and Shapiro, example 8.1", 8000, 8, 0, 1, 0.371},
    {"Moran and Shapiro, example 8.2", 8000, 8, 0, 0.85, 0.314}};

static RankineCycle example(int i)
{
    double t = EXAMPLE[i].inlet > 0 ? EXAMPLE[i].inlet + 273.15 : 0;
    return (RankineCycle){1e3 * EXAMPLE[i].boiler, 1e3 * EXAMPLE[i].condenser, t, EXAMPLE[i].eta,
                          EXAMPLE[i].eta};
}

/* S10, S11: the printed efficiencies; half a unit of the last digit, and as much again for the
 * rounding of the table values they were computed from. */
static void test_rankine_examples(void)
{
    double err = 0;
    int compared = 0;
    for (int i = 0; i < EXAMPLES; i++) {
        RankineCycle c = example(i);
        RankineResult r = {0};
        r.efficiency = NAN;
        compared += rankine(&c, &r) == 0;
        printf("  %-32s %.5f, printed %.3f\n", EXAMPLE[i].source, r.efficiency, EXAMPLE[i].printed);
        err = worse(err, fabs(r.efficiency - EXAMPLE[i].printed));
    }
    CHECK(compared == EXAMPLES);
    CHECK_LE(err, 1e-3);
}

/* S10: the states of Moran and Shapiro's example 8.1 against the table values printed there:
 * h1 = 2758.0, s1 = 5.7432, h2 = 1794.8, h3 = 173.88, h4 = 181.94 (kJ/kg, kJ/(kg K)). */
static void test_rankine_states(void)
{
    static const double printed[4] = {2758.0, 1794.8, 173.88, 181.94};
    RankineCycle c = example(4);
    RankineResult r = {0};
    double err = 0;
    CHECK(rankine(&c, &r) == 0);
    for (int i = 0; i < 4; i++) {
        printf("  h%d = %.2f kJ/kg, printed %.2f\n", i + 1, r.state[i].h / 1e3, printed[i]);
        err = worse(err, fabs(r.state[i].h / 1e3 - printed[i]));
    }
    CHECK_LE(err, 1);
    CHECK_LE(fabs(r.state[0].s / 1e3 - 5.7432), 0.002);
}

/* The first law, and the second: no cycle beats Carnot's between its extreme temperatures. */
static void test_rankine_balance(void)
{
    double err = 0;
    int below = 0, rising = 0;
    for (int i = 0; i < EXAMPLES; i++) {
        RankineCycle c = example(i);
        RankineResult r = {0};
        if (rankine(&c, &r) != 0) {
            err = NAN;
            continue;
        }
        err = worse(err, fabs((r.heat_in - r.heat_out) / (r.work_turbine - r.work_pump) - 1));
        below += r.efficiency > 0 && r.efficiency < 1 - r.state[2].t / r.state[0].t;
        rising += c.eta_turbine == 1 ? fabs(r.state[1].s / r.state[0].s - 1) < 1e-10
                                     : r.state[1].s > r.state[0].s && r.state[3].s > r.state[2].s;
    }
    CHECK_LE(err, 1e-12);
    CHECK(below == EXAMPLES);
    CHECK(rising == EXAMPLES);
}

/* S11: the work of the turbine scales with its efficiency, that of the pump with the inverse. */
static void test_rankine_losses(void)
{
    RankineCycle ideal = example(4), real = example(5);
    RankineResult a = {0}, b = {0};
    CHECK(rankine(&ideal, &a) == 0 && rankine(&real, &b) == 0);
    CHECK_REL(b.work_turbine, 0.85 * a.work_turbine, 1e-10);
    CHECK_REL(b.work_pump, a.work_pump / 0.85, 1e-10);
}

static void test_rankine_refusals(void)
{
    RankineCycle c = example(0), bad = c;
    RankineResult r;
    CHECK(rankine(&c, &r) == 0);
    bad.p_condenser = 4e6;
    CHECK(rankine(&bad, &r) == -1);
    bad = c;
    bad.t_inlet = 400;
    CHECK(rankine(&bad, &r) == -1);
    bad = c;
    bad.eta_turbine = 0;
    CHECK(rankine(&bad, &r) == -1);
    bad.eta_turbine = 1.1;
    CHECK(rankine(&bad, &r) == -1);
    bad = c;
    bad.p_boiler = 30e6;
    CHECK(rankine(&bad, &r) == -1);
}

int main(void)
{
    RUN(test_rankine_examples);
    RUN(test_rankine_states);
    RUN(test_rankine_balance);
    RUN(test_rankine_losses);
    RUN(test_rankine_refusals);
    CHECK_DONE();
}
