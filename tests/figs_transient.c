/* Figures of docs/theory/03-transient-conduction.md. */
#include "../src/svg.h"
#include "../src/transient.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { CELLS = 100, EVERY = 5, DOTS = CELLS / EVERY, N = 101, STEPS = 400 };

static const char *COLORS[4] = {"#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"};

/* Steel, 20 mm thick, as in tests/test_transient.c. */
static Slab steel(double bi)
{
    return (Slab){0.01, 50, 7800, 480, bi * 50 / 0.01};
}

static double seconds(const Slab *s, double fo)
{
    return fo * s->density * s->heat_capacity * s->half_thickness * s->half_thickness / s->conductivity;
}

/* The series of S06 for Bi = 1. */
static double series(double x, double fo)
{
    const double pi = acos(-1);
    double sum = 0;
    for (int n = 0; n < 40; n++) {
        double lo = n * pi, hi = (n + 0.5) * pi;
        for (int i = 0; i < 80; i++) {
            double mid = 0.5 * (lo + hi);
            *(mid * tan(mid) < 1 ? &lo : &hi) = mid;
        }
        sum += 4 * sin(lo) / (2 * lo + sin(2 * lo)) * cos(lo * x) * exp(-lo * lo * fo);
    }
    return sum;
}

static int profiles(void)
{
    static const double fos[4] = {0.1, 0.3, 0.8, 2};
    static const char *names[4] = {"Fo = 0.1", "Fo = 0.3", "Fo = 0.8", "Fo = 2"};
    static double x[N], y[4][N], cx[DOTS], cy[4][DOTS], theta[CELLS];
    Series s[8];
    Slab slab = steel(1);
    double done = 0;
    for (int i = 0; i < CELLS; i++) {
        theta[i] = 1;
    }
    for (int c = 0; c < 4; c++) {
        int steps = (int)lround((fos[c] - done) / 2.5e-4);
        if (slab_cool(&slab, CELLS, seconds(&slab, 2.5e-4), steps, theta) != 0) {
            return -1;
        }
        done = fos[c];
        for (int i = 0; i < N; i++) {
            x[i] = (double)i / (N - 1);
            y[c][i] = series(x[i], fos[c]);
        }
        for (int i = 0; i < DOTS; i++) {
            cy[c][i] = theta[i * EVERY + 2];
            cx[i] = (i * EVERY + 2 + 0.5) / CELLS;
        }
        fprintf(values, "| transient-slab.svg | Bi = 1, Fo = %.1f (%.3f s) | innermost cell %.6f, outermost "
                        "cell %.6f of theta_0 (series %.6f, %.6f) |\n",
                fos[c], seconds(&slab, fos[c]), theta[0], theta[CELLS - 1], series(0.5 / CELLS, fos[c]),
                series(1 - 0.5 / CELLS, fos[c]));
        s[c] = (Series){names[c], x, y[c], N, COLORS[c], SVG_LINE};
        s[4 + c] = (Series){c == 0 ? "slab_cool (dots)" : NULL, cx, cy[c], DOTS, COLORS[c], SVG_DOTS};
    }
    Chart c = {"Cooling slab, Bi = 1", "x / L (0 = middle, 1 = face)", "theta / theta_0", 0, 1, 0, 1,
               NULL, 0, 0};
    return svg_plot(fig_path("transient-slab.svg"), &c, s, 8);
}

static int lumped(void)
{
    static const double bis[2] = {0.1, 1};
    static const char *names[4] = {"middle, Bi = 0.1", "face, Bi = 0.1", "middle, Bi = 1", "face, Bi = 1"};
    static double t[STEPS + 1], y[5][STEPS + 1], theta[CELLS];
    Series s[5];
    for (int b = 0; b < 2; b++) {
        Slab slab = steel(bis[b]);
        double dt = seconds(&slab, 0.01 / bis[b]), worst = 0;
        for (int i = 0; i < CELLS; i++) {
            theta[i] = 1;
        }
        y[2 * b][0] = y[2 * b + 1][0] = y[4][0] = 1;
        for (int k = 1; k <= STEPS; k++) {
            if (slab_cool(&slab, CELLS, dt / 100, 100, theta) != 0) {
                return -1;
            }
            t[k] = 0.01 * k;
            y[2 * b][k] = theta[0];
            y[2 * b + 1][k] = theta[CELLS - 1];
            y[4][k] = lumped_cooling(slab.h, 1, slab.density, slab.half_thickness, slab.heat_capacity,
                                     1, k * dt);
            worst = fmax(worst, fmax(fabs(theta[0] - y[4][k]), fabs(theta[CELLS - 1] - y[4][k])));
        }
        fprintf(values, "| transient-lumped.svg | Bi = %.1f, every 0.01 of Bi Fo | largest difference "
                        "from the lumped model %.4f of theta_0 |\n",
                bis[b], worst);
    }
    s[0] = (Series){"lumped_cooling", t, y[4], STEPS + 1, "#222222", SVG_LINE};
    for (int c = 0; c < 4; c++) {
        s[c + 1] = (Series){names[c], t, y[c], STEPS + 1, COLORS[c], SVG_LINE};
    }
    Chart c = {"The lumped model against the middle and the face of a slab", "Bi Fo = h A t / (rho V c)",
               "theta / theta_0", 0, 4, 0, 1, NULL, 0, 4};
    return svg_plot(fig_path("transient-lumped.svg"), &c, s, 5);
}

int figs_transient(void)
{
    return profiles() | lumped();
}
