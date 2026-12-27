/* Figures of docs/theory/02-fins.md. */
#include "../src/fin.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { CELLS = 50, N = 301, DOTS = 10 };

/* The pin of tests/test_fin.c. */
static Fin pin(double ml, double tip)
{
    const double d = 0.005, k = 200, h = 40, m = sqrt(4 * h / (k * d)), pi = acos(-1);
    return (Fin){ml / m, pi * d * d / 4, pi * d, k, h, tip * k * m};
}

static int efficiency(void)
{
    static double x[N], y[N], dx[DOTS], dy[DOTS];
    for (int i = 0; i < N; i++) {
        x[i] = 5.0 * i / (N - 1);
        y[i] = i == 0 ? 1 : tanh(x[i]) / x[i];
    }
    for (int i = 0; i < DOTS; i++) {
        dx[i] = 0.5 * (i + 1);
        Fin f = pin(dx[i], 0);
        dy[i] = fin_efficiency(&f, CELLS);
        if (i == 1 || i == 5 || i == 9) {
            fprintf(values, "| fin-efficiency.svg | m L = %.0f (L = %.4f m), 50 cells | efficiency %.6f, "
                            "tanh(mL)/(mL) = %.6f |\n",
                    dx[i], f.length, dy[i], tanh(dx[i]) / dx[i]);
        }
    }
    Series s[2] = {{"tanh(mL) / (mL)", x, y, N, "#222222", SVG_LINE},
                   {"fin_efficiency, 50 cells", dx, dy, DOTS, "#d62728", SVG_DOTS}};
    Chart c = {"Efficiency of a straight fin with an insulated tip", "m L", "efficiency", 0, 5, 0, 1,
               NULL, 0, 0};
    return svg_plot(fig_path("fin-efficiency.svg"), &c, s, 2);
}

static int profile(void)
{
    static const double tips[3] = {0, 1, 20};
    static const char *names[3] = {"insulated tip (H = 0)", "H = 1, like an endless fin", "H = 20"};
    static const char *colors[3] = {"#1f77b4", "#2ca02c", "#d62728"};
    static double x[CELLS], theta[3][CELLS];
    Series s[3];
    for (int c = 0; c < 3; c++) {
        Fin f = pin(1, tips[c]);
        double q;
        if (fin_solve(&f, 1, CELLS, &q, theta[c]) != 0) {
            return -1;
        }
        for (int i = 0; i < CELLS; i++) {
            x[i] = (i + 0.5) / CELLS;
        }
        fprintf(values, "| fin-profile.svg | m L = 1, H = %.0f, 50 cells | heat rate %.6f of "
                        "sqrt(h P k A) theta_b |\n",
                tips[c], q / sqrt(f.h * f.perimeter * f.conductivity * f.area));
        s[c] = (Series){names[c], x, theta[c], CELLS, colors[c], SVG_LINE};
    }
    Chart c = {"Temperature along a fin with m L = 1", "x / L", "theta / theta_b", 0, 1, 0, 1, NULL,
               0, 0};
    return svg_plot(fig_path("fin-profile.svg"), &c, s, 3);
}

int figs_fin(void)
{
    return efficiency() | profile();
}
