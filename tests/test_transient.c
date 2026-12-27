/* A cooling slab against the exact series, and the lumped model against the slab (S06 and S07 of
 * docs/theory/03-transient-conduction.md). The series is written out here, independently of
 * src/transient.c. */
#include "../src/transient.h"
#include "check.h"

#include <math.h>

static const double PI = 3.14159265358979323846;

enum { CELLS = 100, TERMS = 40 };

/* Steel, 20 mm thick, with the film coefficient that gives the Biot number bi. */
static Slab steel(double bi)
{
    return (Slab){0.01, 50, 7800, 480, bi * 50 / 0.01};
}

/* The time in which the Fourier number k t / (rho c L^2) grows by fo. */
static double seconds(const Slab *s, double fo)
{
    return fo * s->density * s->heat_capacity * s->half_thickness * s->half_thickness / s->conductivity;
}

/* sum_n C_n cos(z_n x) exp(-z_n^2 fo), z_n tan z_n = bi, C_n = 4 sin z_n / (2 z_n + sin 2 z_n). */
static double series(double bi, double x, double fo)
{
    double sum = 0;
    for (int n = 0; n < TERMS; n++) {
        double lo = n * PI, hi = (n + 0.5) * PI;
        for (int i = 0; i < 80; i++) {
            double mid = 0.5 * (lo + hi);
            *(mid * tan(mid) < bi ? &lo : &hi) = mid; /* the tangent rises from 0 to infinity */
        }
        double z = 0.5 * (lo + hi);
        sum += 4 * sin(z) / (2 * z + sin(2 * z)) * cos(z * x) * exp(-z * z * fo);
    }
    return sum;
}

/* S06: every cell against the series, Biot numbers from 0.01 to 10, Fourier numbers from 0.1. */
static void test_slab_series(void)
{
    static const double bis[5] = {0.01, 0.1, 1, 3, 10}, fos[5] = {0.1, 0.2, 0.5, 1, 2};
    double err = 0, theta[CELLS];
    int compared = 0;
    for (int b = 0; b < 5; b++) {
        Slab s = steel(bis[b]);
        double done = 0;
        for (int i = 0; i < CELLS; i++) {
            theta[i] = 1;
        }
        for (int f = 0; f < 5; f++) {
            int steps = (int)lround((fos[f] - done) / 2.5e-4);
            if (slab_cool(&s, CELLS, seconds(&s, 2.5e-4), steps, theta) != 0) {
                continue;
            }
            done = fos[f];
            for (int i = 0; i < CELLS; i++) {
                err = worse(err, fabs(theta[i] - series(bis[b], (i + 0.5) / CELLS, fos[f])));
            }
            compared++;
        }
    }
    CHECK(compared == 25);
    CHECK_LE(err, 1e-3);
}

/* S06: the heat that leaves through the face is the heat the slab loses. */
static void test_slab_energy(void)
{
    enum { STEPS = 200 };
    Slab s = steel(1);
    const double dt = seconds(&s, 1e-3), dx = s.half_thickness / CELLS;
    const double film = 1 / (1 / s.h + dx / (2 * s.conductivity)); /* cell centre to the fluid */
    double theta[CELLS], before = 0, after = 0, out = 0;
    int ran = 0;
    for (int i = 0; i < CELLS; i++) {
        theta[i] = 80;
        before += s.density * s.heat_capacity * dx * theta[i];
    }
    for (int k = 0; k < STEPS; k++) {
        double was = theta[CELLS - 1];
        ran += slab_cool(&s, CELLS, dt, 1, theta) == 0;
        out += film * dt * 0.5 * (was + theta[CELLS - 1]);
    }
    for (int i = 0; i < CELLS; i++) {
        after += s.density * s.heat_capacity * dx * theta[i];
    }
    CHECK(ran == STEPS);
    CHECK_REL(out, before - after, 1e-10);
}

/* S07: the largest difference between the lumped temperature and any point of the slab, over all
 * times until the slab has cooled to 2 %. */
static void test_lumped_agrees(void)
{
    static const double bis[4] = {0.1, 0.05, 0.02, 0.01};
    double theta[CELLS], last = 0;
    int compared = 0;
    for (int b = 0; b < 4; b++) {
        Slab s = steel(bis[b]);
        const double fo = 0.01, dt = seconds(&s, fo);
        const int steps = (int)(4 / (bis[b] * fo));
        double worst = 0;
        for (int i = 0; i < CELLS; i++) {
            theta[i] = 1;
        }
        for (int k = 1; k <= steps; k++) {
            if (slab_cool(&s, CELLS, dt / 4, 4, theta) != 0) {
                worst = NAN;
                break;
            }
            double lumped = lumped_cooling(s.h, 1, s.density, s.half_thickness, s.heat_capacity, 1, k * dt);
            for (int i = 0; i < CELLS; i++) {
                worst = worse(worst, fabs(theta[i] - lumped));
            }
        }
        printf("  Bi = %.2f: largest difference %.5f = %.4f Bi\n", bis[b], worst, worst / bis[b]);
        CHECK(worst <= bis[b] / 2); /* 5 % at Bi = 0.1 */
        last = worst / bis[b];
        compared++;
    }
    CHECK(compared == 4);
    CHECK_REL(last, 1.0 / 3, 0.1);
}

/* S07: the formula itself, for a steel ball of 10 mm diameter (volume / area = d / 6). */
static void test_lumped_formula(void)
{
    double d = 0.01, area = PI * d * d, volume = PI * d * d * d / 6;
    double tau = 7800 * 480 * d / (6 * 20.0); /* 312 s */
    CHECK_REL(tau, 312, 1e-12);
    CHECK_REL(lumped_cooling(20, area, 7800, volume, 480, 80, tau), 80 / exp(1), 1e-12);
    CHECK_REL(lumped_cooling(20, area, 7800, volume, 480, 80, tau * log(2)), 40, 1e-12);
    CHECK(lumped_cooling(20, area, 7800, volume, 480, 80, 0) == 80);
}

static void test_transient_refusals(void)
{
    Slab good = steel(1), bad = good;
    double theta[4] = {1, 1, 1, 1};
    CHECK_REL(biot_number(&good), 1, 1e-15);
    CHECK(slab_cool(&good, 4, 1, 1, theta) == 0);
    CHECK(slab_cool(&good, 0, 1, 1, theta) == -1 && slab_cool(&good, 4, 0, 1, theta) == -1);
    CHECK(slab_cool(&good, 4, 1, -1, theta) == -1);
    bad.conductivity = -1;
    CHECK(slab_cool(&bad, 4, 1, 1, theta) == -1 && isnan(biot_number(&bad)));
    CHECK(isnan(lumped_cooling(1, 1, 1, 0, 1, 1, 1)) && isnan(lumped_cooling(-1, 1, 1, 1, 1, 1, 1)));
}

int main(void)
{
    RUN(test_slab_series);
    RUN(test_slab_energy);
    RUN(test_lumped_agrees);
    RUN(test_lumped_formula);
    RUN(test_transient_refusals);
    CHECK_DONE();
}
