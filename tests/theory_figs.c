/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * Everything is computed by the models in src/; nothing is drawn by hand. */
#include "../src/wall.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static char dir[512];
FILE *values;

enum { NX = 96, NY = 320 };

const char *fig_path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

/* S01: temperature through plaster, brick and mineral wool between room and outside air. */
static int series(void)
{
    const Layer layers[3] = {{0.015, 0.7}, {0.2, 0.72}, {0.1, 0.04}};
    const Fluid in = {8, 20}, out = {25, -5};
    const double air = 0.03; /* drawn width of each film, m */
    double r = 1 / in.h + 1 / out.h, x[6], net[6], faces[4], q;
    for (int j = 0; j < 3; j++) {
        r += layers[j].thickness / layers[j].conductivity;
    }
    double qn = (in.t - out.t) / r;
    /* The network: air, the inner surface, the interfaces, the outer surface, air. */
    x[0] = -air;
    net[0] = in.t;
    x[1] = 0;
    net[1] = in.t - qn / in.h;
    for (int j = 0; j < 3; j++) {
        x[j + 2] = x[j + 1] + layers[j].thickness;
        net[j + 2] = net[j + 1] - qn * layers[j].thickness / layers[j].conductivity;
    }
    x[5] = x[4] + air;
    net[5] = out.t;
    if (wall_series(layers, 3, in, out, 7, &q, faces) != 0) {
        return -1;
    }
    double worst = 0;
    for (int j = 0; j <= 3; j++) {
        double d = fabs(faces[j] - net[j + 1]) / (in.t - out.t);
        worst = d <= worst ? worst : d;
    }
    fprintf(values, "| series.svg | plaster 15 mm, brick 200 mm, mineral wool 100 mm; 20 C (h = 8) to "
                    "-5 C (h = 25); 7 cells per layer | q = %.9f W/m^2 (network %.9f W/m^2, R = %.6f "
                    "m^2 K/W); surfaces and interfaces %.6f, %.6f, %.6f, %.6f C, largest difference "
                    "%.1e of dT |\n",
            q, qn, r, faces[0], faces[1], faces[2], faces[3], worst);
    Series s[2] = {{"resistance network", x, net, 6, "#1f77b4", SVG_LINE},
                   {"wall_series, 7 cells per layer", x + 1, faces, 4, "#d62728", SVG_DOTS}};
    Chart ch = {"Temperature through a three-layer wall", "x (m)", "temperature (C)", -0.05, 0.35,
                -10, 30, NULL, 0, 4};
    return svg_plot(fig_path("series.svg"), &ch, s, 2);
}

/* S02: heat flux through the warm face of the stud wall against the height. */
static int parallel(void)
{
    enum { PX = 20, PY = 50 };
    static double k[PX * PY], t[PX * PY], y[PY], qm[PY], ly[4 * 2], lq[4 * 2];
    const double L = 0.2, H = 1.0, dt = 20;
    for (int j = 0; j < PY; j++) {
        double yc = (j + 0.5) * H / PY;
        for (int i = 0; i < PX; i++) {
            k[j * PX + i] = (yc < 0.1 || (yc >= 0.6 && yc < 0.7)) ? 0.13 : 0.04;
        }
    }
    double qh, qc;
    if (wall_2d(PX, PY, L, H, k, dt, 0, &qh, &qc, t) != 0) {
        return -1;
    }
    double worst = 0;
    for (int j = 0; j < PY; j++) {
        double kw = k[j * PX];
        y[j] = (j + 0.5) * H / PY;
        qm[j] = 2 * kw / (L / PX) * (dt - t[j * PX]);
        double d = fabs(qm[j] - kw * dt / L) / (kw * dt / L);
        worst = d <= worst ? worst : d;
    }
    /* The network as steps: 0.13 dT / L on the studs, 0.04 dT / L on the insulation. */
    static const double edges[5] = {0, 0.1, 0.6, 0.7, 1.0};
    for (int s = 0; s < 4; s++) {
        double kk = s % 2 == 0 ? 0.13 : 0.04;
        ly[2 * s] = edges[s];
        ly[2 * s + 1] = edges[s + 1];
        lq[2 * s] = lq[2 * s + 1] = kk * dt / L;
    }
    fprintf(values, "| parallel.svg | stud wall 0.2 m x 1 m, 20 x 50 cells, 20 C to 0 C | Q' = %.12f "
                    "W/m through the warm face and %.12f W/m through the cold face (network 5.8 "
                    "W/m); row fluxes within %.1e of k_j dT / L |\n",
            qh, qc, worst);
    Series s[2] = {{"k_j dT / L", ly, lq, 8, "#1f77b4", SVG_LINE},
                   {"wall_2d, 20 x 50 cells", y, qm, PY, "#d62728", SVG_DOTS}};
    Chart ch = {"Heat flux through studs and insulation side by side", "height y (m)",
                "heat flux at the warm face (W/m^2)", 0, 1, 0, 20, NULL, 0, 5};
    return svg_plot(fig_path("parallel.svg"), &ch, s, 2);
}

/* S03: the heat rate of the thermal bridge against the grid, between the two networks. */
static int bounds(void)
{
    enum { G = 5 };
    static double k[NX * NY], t[NX * NY], gm[G], gq[G], bx[2], ba[2], bi[2];
    const double L = 0.3, H = 1.0, dt = 20;
    const double qa = dt * (0.1 / (0.1 / 1 + 0.1 / 50 + 0.1 / 1) + 0.9 / (0.1 / 1 + 0.1 / 0.04 + 0.1 / 1));
    const double qi = dt / (0.1 / (1 * H) + 0.1 / (50 * 0.1 + 0.04 * 0.9) + 0.1 / (1 * H));
    double balance = 0;
    for (int g = 0; g < G; g++) {
        int m = 2 << g, nx = 3 * m, ny = 10 * m;
        for (int j = 0; j < ny; j++) {
            for (int i = 0; i < nx; i++) {
                double x = (i + 0.5) * L / nx, y = (j + 0.5) * H / ny;
                k[j * nx + i] = (x < 0.1 || x >= 0.2) ? 1.0 : (y < 0.1 ? 50.0 : 0.04);
            }
        }
        double qh, qc;
        if (wall_2d(nx, ny, L, H, k, dt, 0, &qh, &qc, t) != 0) {
            return -1;
        }
        gm[g] = m;
        gq[g] = qh;
        double d = fabs(qh - qc) / qh;
        balance = d <= balance ? balance : d;
    }
    fprintf(values, "| bounds.svg | thermal bridge 0.3 m x 1 m, 3m x 10m cells | Q' = %.6f, %.6f, "
                    "%.6f, %.6f, %.6f W/m for m = 2, 4, 8, 16, 32; adiabatic-plane network %.6f W/m, "
                    "isothermal-plane network %.6f W/m; heat in against heat out within %.1e |\n",
            gq[0], gq[1], gq[2], gq[3], gq[4], qa, qi, balance);
    bx[0] = 0;
    bx[1] = 40;
    ba[0] = ba[1] = qa;
    bi[0] = bi[1] = qi;
    Series s[3] = {{"isothermal planes (upper)", bx, bi, 2, "#2ca02c", SVG_LINE},
                   {"wall_2d", gm, gq, G, "#d62728", SVG_LINE_DOTS},
                   {"adiabatic planes (lower)", bx, ba, 2, "#1f77b4", SVG_LINE}};
    Chart ch = {"Heat rate of a wall with a steel stud against the grid", "m (3m x 10m cells)",
                "heat rate Q' (W/m)", 0, 40, 0, 120, NULL, 0, 4};
    return svg_plot(fig_path("bounds.svg"), &ch, s, 3);
}

int main(int argc, char **argv)
{
    if (argc != 2 || strlen(argv[1]) >= sizeof dir) {
        fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
        return 2;
    }
    strcpy(dir, argv[1]);
    values = fopen(fig_path("values.md"), "w");
    if (!values) {
        perror("values.md");
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); "
                    "do not edit by hand.\n\n| Figure | Point | Value |\n|---|---|---|\n");
    int bad = series() | parallel() | bounds() | figs_fin() | figs_transient() | figs_exchanger() | figs_rankine() | figs_brayton();
    if (fclose(values) != 0 || bad) {
        fprintf(stderr, "theory_figs: could not write every figure\n");
        return 1;
    }
    return 0;
}
