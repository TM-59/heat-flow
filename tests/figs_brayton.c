/* Figures of docs/theory/06-brayton-cycle.md. */
#include "../src/brayton.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { N = 301, DOTS = 10, STEPS = 4000 };

static int ideal(void)
{
    static const double gamma[3] = {5.0 / 3, 1.4, 1.3};
    static const char *names[3] = {"formula, gamma = 5/3 (helium)", "formula, gamma = 1.4 (air)",
                                   "formula, gamma = 1.3 (burnt gas)"};
    static const char *colors[3] = {"#2ca02c", "#1f77b4", "#ff7f0e"};
    static double r[N], e[3][N], at[3 * DOTS], sim[3 * DOTS];
    Series s[4];
    for (int k = 0; k < 3; k++) {
        for (int i = 0; i < N; i++) {
            r[i] = 1 + 39.0 * i / (N - 1);
            e[k][i] = brayton_ideal_efficiency(gamma[k], r[i]);
        }
        for (int i = 0; i < DOTS; i++) {
            BraytonResult x;
            BraytonCycle c = {1005, gamma[k], 300, 1700, 4.0 * (i + 1), 1, 1};
            if (brayton_simulate(&c, STEPS, &x) != 0) {
                return -1;
            }
            at[k * DOTS + i] = c.ratio;
            sim[k * DOTS + i] = x.efficiency;
        }
        fprintf(values, "| brayton-ideal.svg | %s | simulated efficiency %.6f at r = 8, %.6f at r = 40 |\n",
                names[k] + 9, sim[k * DOTS + 1], sim[k * DOTS + 9]);
        s[k] = (Series){names[k], r, e[k], N, colors[k], SVG_LINE};
    }
    s[3] = (Series){"simulated", at, sim, 3 * DOTS, "#d62728", SVG_DOTS};
    Chart c = {"Efficiency of the ideal Brayton cycle", "pressure ratio", "efficiency", 0, 40, 0, 0.8, NULL, 0,
               4};
    return svg_plot(fig_path("brayton-ideal.svg"), &c, s, 4);
}

static int work(void)
{
    static const double eta[2][2] = {{1, 1}, {0.8, 0.85}};
    static const char *names[2] = {"no losses", "compressor 0.80, turbine 0.85"};
    static const char *colors[2] = {"#1f77b4", "#ff7f0e"};
    static double r[N], w[2][N], best[2], top[2];
    Series s[3];
    for (int k = 0; k < 2; k++) {
        BraytonResult x;
        BraytonCycle c = {1005, 1.4, 300, 1700, 0, eta[k][0], eta[k][1]};
        for (int i = 0; i < N; i++) {
            r[i] = c.ratio = 1.2 + 54.8 * i / (N - 1);
            if (brayton_simulate(&c, STEPS, &x) != 0) {
                return -1;
            }
            w[k][i] = (x.work_turbine - x.work_compressor) / 1e3;
        }
        best[k] = c.ratio = brayton_best_ratio(&c);
        if (brayton_simulate(&c, STEPS, &x) != 0) {
            return -1;
        }
        top[k] = (x.work_turbine - x.work_compressor) / 1e3;
        fprintf(values, "| brayton-work.svg | %s | best ratio %.3f, %.2f kJ/kg, efficiency %.4f |\n", names[k],
                best[k], top[k], x.efficiency);
        s[k] = (Series){names[k], r, w[k], N, colors[k], SVG_LINE};
    }
    s[2] = (Series){"best ratio", best, top, 2, "#d62728", SVG_DOTS};
    Chart c = {"Net work of a gas turbine, 300 K to 1700 K", "pressure ratio", "net work (kJ/kg)", 0, 56, 0, 700,
               NULL, 0, 7};
    return svg_plot(fig_path("brayton-work.svg"), &c, s, 3);
}

int figs_brayton(void)
{
    return ideal() | work();
}
