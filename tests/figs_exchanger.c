/* Figures of docs/theory/04-heat-exchangers.md. */
#include "../src/exchanger.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { N = 301 };

static const char *NAMES[3] = {"parallel flow", "counterflow", "one shell pass, two tube passes"};
static const char *COLORS[3] = {"#ff7f0e", "#1f77b4", "#2ca02c"};

static int effectiveness(void)
{
    static double ntu[N], e[4][N];
    Series s[4];
    for (int i = 0; i < N; i++) {
        ntu[i] = 6.0 * i / (N - 1);
        for (int k = 0; k < 3; k++) {
            e[k][i] = hx_effectiveness((ExchangerKind)k, ntu[i], 1);
        }
        e[3][i] = hx_effectiveness(HX_COUNTER, ntu[i], 0);
    }
    for (int k = 0; k < 3; k++) {
        fprintf(values, "| hx-effectiveness.svg | %s, C_r = 1 | effectiveness %.6f at NTU = 2, %.6f at NTU = 6 |\n",
                NAMES[k], hx_effectiveness((ExchangerKind)k, 2, 1), hx_effectiveness((ExchangerKind)k, 6, 1));
        s[k] = (Series){NAMES[k], ntu, e[k], N, COLORS[k], SVG_LINE};
    }
    s[3] = (Series){"every arrangement, C_r = 0", ntu, e[3], N, "#aaaaaa", SVG_LINE};
    Chart c = {"Effectiveness of heat exchangers with C_r = 1", "NTU", "effectiveness", 0, 6, 0, 1, NULL, 0,
               5};
    return svg_plot(fig_path("hx-effectiveness.svg"), &c, s, 4);
}

static int balance(void)
{
    const Exchanger x = {800, 1600, 1600, 90, 15};
    static double q[N], rate[3][N], dots[3];
    static const double ends[2] = {0, 60};
    Series s[5];
    for (int k = 0; k < 3; k++) {
        for (int i = 0; i < N; i++) {
            q[i] = 60.0 * i / (N - 1);
            rate[k][i] = hx_surface_rate((ExchangerKind)k, &x, 1000 * q[i]) / 1000;
        }
        dots[k] = hx_duty_ntu((ExchangerKind)k, &x) / 1000;
        fprintf(values, "| hx-balance.svg | %s, C = 800 and 1600 W/K, U A = 1600 W/K, 90 and 15 C | %.9f kW "
                        "by NTU, %.9f kW by LMTD |\n",
                NAMES[k], dots[k], hx_duty_lmtd((ExchangerKind)k, &x) / 1000);
        s[k] = (Series){NAMES[k], q, rate[k], N, COLORS[k], SVG_LINE};
    }
    s[3] = (Series){"equal", ends, ends, 2, "#aaaaaa", SVG_LINE};
    s[4] = (Series){"hx_duty_ntu", dots, dots, 3, "#d62728", SVG_DOTS};
    Chart c = {"The heat the surface transfers for assumed outlets", "assumed heat rate (kW)",
               "U A F dT_lm (kW)", 0, 60, 0, 120, NULL, 0, 6};
    return svg_plot(fig_path("hx-balance.svg"), &c, s, 5);
}

int figs_exchanger(void)
{
    return effectiveness() | balance();
}
