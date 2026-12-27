/* Water and steam against the values that the release IAPWS R7-97(2012) prints for checking a
 * program (tables 5, 15, 35 and 36), nine digits each, and against identities. */
#include "../src/steam.h"
#include "check.h"

#include <math.h>

/* p (MPa), T (K), v (m^3/kg), h (kJ/kg), s (kJ/(kg K)). */
static const double PRINTED[6][5] = {
    {3, 300, 0.100215168e-2, 115.331273, 0.392294792},
    {80, 300, 0.971180894e-3, 184.142828, 0.368563852},
    {3, 500, 0.120241800e-2, 975.542239, 2.58041912},
    {0.0035, 300, 39.4913866, 2549.91145, 8.52238967},
    {0.0035, 700, 92.3015898, 3335.68375, 10.1749996},
    {30, 700, 0.542946619e-2, 2631.49474, 5.17540298}};

static void test_steam_printed_states(void)
{
    double err = 0;
    int compared = 0;
    for (int i = 0; i < 6; i++) {
        const double *r = PRINTED[i];
        Steam s;
        if (steam_state(1e6 * r[0], r[1], &s) == 0) {
            err = worse(err, fabs(s.v / r[2] - 1));
            err = worse(err, fabs(s.h / (1e3 * r[3]) - 1));
            err = worse(err, fabs(s.s / (1e3 * r[4]) - 1));
            compared++;
        }
    }
    CHECK(compared == 6);
    CHECK_LE(err, 5e-9);
}

static void test_steam_boiling_line(void)
{
    CHECK_REL(steam_saturation_pressure(300), 0.353658941e4, 5e-9);
    CHECK_REL(steam_saturation_pressure(500), 0.263889776e7, 5e-9);
    CHECK_REL(steam_saturation_pressure(600), 0.123443146e8, 5e-9);
    CHECK_REL(steam_saturation_temperature(1e5), 372.755919, 5e-9);
    CHECK_REL(steam_saturation_temperature(1e6), 453.035632, 5e-9);
    CHECK_REL(steam_saturation_temperature(1e7), 584.149488, 5e-9);
}

/* On the boiling line liquid and vapour have the same Gibbs energy h - T s, within the consistency
 * of the separate equations; states found again from their entropy and enthalpy. */
static void test_steam_consistent(void)
{
    double gibbs = 0, back = 0;
    int compared = 0;
    for (int i = 0; i <= 40; i++) {
        double p = 1000 * pow(16000, i / 40.0);
        Steam f, g, s;
        if (steam_saturated(p, &f, &g) != 0) {
            continue;
        }
        gibbs = worse(gibbs, fabs((f.h - f.t * f.s) - (g.h - g.t * g.s)) / (g.h - f.h));
        const double wants[3] = {0.5 * (f.s + g.s), 0.9 * f.s, g.s + 300};
        for (int k = 0; k < 3; k++) {
            Steam e;
            if (steam_at_entropy(p, wants[k], &s) != 0 || steam_at_enthalpy(p, s.h, &e) != 0) {
                back = NAN;
                continue;
            }
            back = worse(back, fabs(s.s / wants[k] - 1));
            back = worse(back, fabs(e.s / wants[k] - 1));
            back = worse(back, fabs(s.x - (k == 0 ? 0.5 : k - 1)));
        }
        compared++;
    }
    CHECK(compared == 41);
    CHECK_LE(gibbs, 5e-4);
    CHECK_LE(back, 1e-10);
}

static void test_steam_refusals(void)
{
    Steam s, f, g;
    CHECK(steam_state(1e5, 300, &s) == 0 && s.x == 0 && steam_state(1e5, 400, &s) == 0 && s.x == 1);
    CHECK(steam_state(25e6, 650, &s) == -1 && steam_state(1e5, 1100, &s) == -1);
    CHECK(steam_state(0, 300, &s) == -1 && steam_state(1e5, NAN, &s) == -1);
    CHECK(steam_saturated(17e6, &f, &g) == -1 && steam_saturated(600, &f, &g) == -1);
    CHECK(steam_at_entropy(1e5, 20e3, &s) == -1 && steam_at_enthalpy(1e5, -1e5, &s) == -1);
    CHECK(isnan(steam_saturation_pressure(700)) && isnan(steam_saturation_temperature(23e6)));
}

int main(void)
{
    RUN(test_steam_printed_states);
    RUN(test_steam_boiling_line);
    RUN(test_steam_consistent);
    RUN(test_steam_refusals);
    CHECK_DONE();
}
