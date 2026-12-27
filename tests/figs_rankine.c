/* Figures of docs/theory/05-rankine-cycle.md. */
#include "../src/rankine.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { N = 201, LOOP = 400 };

static int ts(void)
{
    const RankineCycle cycle = {3e6, 10e3, 623.15, 1, 1};
    RankineResult r;
    static double fs[N], gs[N], tb[N], xs[LOOP + 1], xt[LOOP + 1], cs[4], ct[4];
    if (rankine(&cycle, &r) != 0) {
        return -1;
    }
    for (int i = 0; i < N; i++) {
        Steam f, g;
        double p = 700 * pow(16.5e6 / 700, i / (N - 1.0));
        if (steam_saturated(p, &f, &g) != 0) {
            return -1;
        }
        fs[i] = f.s / 1e3;
        gs[i] = g.s / 1e3;
        tb[i] = f.t - 273.15;
    }
    /* Boiler at constant pressure from state 4 to 1, turbine to 2, condenser to 3, pump to 4. */
    for (int i = 0; i < LOOP - 2; i++) {
        Steam at;
        double s = r.state[3].s + (r.state[0].s - r.state[3].s) * i / (LOOP - 3);
        if (steam_at_entropy(cycle.p_boiler, s, &at) != 0) {
            return -1;
        }
        xs[i] = at.s / 1e3;
        xt[i] = at.t - 273.15;
    }
    for (int i = 0; i < 3; i++) {
        xs[LOOP - 2 + i] = r.state[i + 1].s / 1e3;
        xt[LOOP - 2 + i] = r.state[i + 1].t - 273.15;
    }
    for (int i = 0; i < 4; i++) {
        cs[i] = r.state[i].s / 1e3;
        ct[i] = r.state[i].t - 273.15;
        fprintf(values, "| rankine-ts.svg | state %d | %.4f MPa, %.2f C, h = %.2f kJ/kg, s = %.4f kJ/(kg K) |\n",
                i + 1, r.state[i].p / 1e6, ct[i], r.state[i].h / 1e3, cs[i]);
    }
    fprintf(values, "| rankine-ts.svg | cycle | efficiency %.5f, vapour fraction %.4f after the turbine |\n",
            r.efficiency, r.state[1].x);
    Series s[4] = {{"boiling liquid", fs, tb, N, "#1f77b4", SVG_LINE},
                   {"dry vapour", gs, tb, N, "#ff7f0e", SVG_LINE},
                   {"cycle", xs, xt, LOOP + 1, "#222222", SVG_LINE},
                   {"states 1 to 4", cs, ct, 4, "#d62728", SVG_DOTS}};
    Chart c = {"Ideal Rankine cycle, 3 MPa and 350 C to 10 kPa", "entropy (kJ/(kg K))", "temperature (C)", 0,
               10, 0, 400, NULL, 0, 4};
    return svg_plot(fig_path("rankine-ts.svg"), &c, s, 4);
}

static int pressure(void)
{
    static const double inlet[3] = {873.15, 673.15, 673.15}, eta[3] = {1, 1, 0.85};
    static const char *names[3] = {"600 C, ideal", "400 C, ideal", "400 C, turbine and pump 0.85"};
    static const char *colors[3] = {"#d62728", "#1f77b4", "#2ca02c"};
    static double p[N], e[3][N];
    Series s[3];
    for (int k = 0; k < 3; k++) {
        for (int i = 0; i < N; i++) {
            RankineResult r;
            p[i] = 0.5 + 15.5 * i / (N - 1);
            RankineCycle c = {1e6 * p[i], 10e3, inlet[k], eta[k], eta[k]};
            if (rankine(&c, &r) != 0) {
                return -1;
            }
            e[k][i] = r.efficiency;
        }
        fprintf(values, "| rankine-pressure.svg | %s | efficiency %.4f at 0.5 MPa, %.4f at 16 MPa |\n", names[k],
                e[k][0], e[k][N - 1]);
        s[k] = (Series){names[k], p, e[k], N, colors[k], SVG_LINE};
    }
    Chart c = {"Rankine cycle with the condenser at 10 kPa", "boiler pressure (MPa)", "efficiency", 0, 16, 0.2,
               0.45, NULL, 0, 5};
    return svg_plot(fig_path("rankine-pressure.svg"), &c, s, 3);
}

int figs_rankine(void)
{
    return ts() | pressure();
}
