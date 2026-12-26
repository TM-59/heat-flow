/* Steady conduction through composite walls against the thermal resistance networks (S01-S03 of
 * docs/theory/01-composite-wall.md). The networks are written out here, independently of
 * src/wall.c. */
#include "../src/wall.h"
#include "check.h"

#include <math.h>

enum { MAXL = 4, NX = 48, NY = 160 };

/* The larger of m and d, and NaN when either is NaN (fmax would drop it and let a NaN pass). */
static double worse(double m, double d)
{
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

/* worse keeps a NaN held in either argument, so an error seeded with NaN for a refused call stays
 * NaN after finite values are folded in. */
static void test_worse_keeps_nan(void)
{
    CHECK(isnan(worse(NAN, 1.0)));
    CHECK(isnan(worse(1.0, NAN)));
    CHECK(worse(1.0, 2.0) == 2.0);
    CHECK(worse(2.0, 1.0) == 2.0);
}

static void fill_nan(double *v, int n)
{
    for (int i = 0; i < n; i++) {
        v[i] = NAN;
    }
}

typedef struct {
    const char *name;
    int count;
    Layer layers[MAXL];
    Fluid inside, outside;
} Wall;

static const Wall walls[3] = {
    {"plaster, brick, mineral wool; room and outside air", 3,
     {{0.015, 0.7}, {0.2, 0.72}, {0.1, 0.04}}, {8, 20}, {25, -5}},
    {"copper and steel, held at 100 and 20 C", 2, {{0.005, 400}, {0.01, 16}}, {INFINITY, 100},
     {INFINITY, 20}},
    {"one steel layer, held at 100 and 20 C", 1, {{0.01, 16}}, {INFINITY, 100}, {INFINITY, 20}},
};

/* The series network: total resistance, flux and the surface and interface temperatures. */
static double network(const Wall *w, double *faces)
{
    double r = 1 / w->inside.h + 1 / w->outside.h;
    for (int j = 0; j < w->count; j++) {
        r += w->layers[j].thickness / w->layers[j].conductivity;
    }
    double q = (w->inside.t - w->outside.t) / r;
    faces[0] = w->inside.t - q / w->inside.h;
    for (int j = 0; j < w->count; j++) {
        faces[j + 1] = faces[j] - q * w->layers[j].thickness / w->layers[j].conductivity;
    }
    return q;
}

/* S01: flux and interface temperatures of three walls on 1, 7 and 50 cells per layer. */
static void test_series_layers(void)
{
    static const int cells[] = {1, 7, 50};
    int solved = 0;
    for (int k = 0; k < 3; k++) {
        const Wall *w = &walls[k];
        double want[MAXL + 1];
        double qn = network(w, want), dt = w->inside.t - w->outside.t;
        printf("  %s: q = %.6f W/m^2\n", w->name, qn);
        for (int c = 0; c < 3; c++) {
            double q = NAN, faces[MAXL + 1];
            fill_nan(faces, MAXL + 1);
            int rc = wall_series(w->layers, w->count, w->inside, w->outside, cells[c], &q, faces);
            double terr = rc == 0 ? 0 : NAN;
            int finite = isfinite(q) != 0;
            for (int j = 0; j <= w->count; j++) {
                terr = worse(terr, fabs(faces[j] - want[j]) / dt);
                finite = finite && isfinite(faces[j]);
            }
            printf("  %d cells per layer\n", cells[c]);
            CHECK_REL(q, qn, 1e-10);
            CHECK_LE(terr, 1e-10);
            solved += rc == 0 && finite;
        }
    }
    CHECK(solved == 9);
}

/* The stud wall of S02: the conductivity of a cell at height y. */
static double stud_wall(double y)
{
    return (y < 0.1 || (y >= 0.6 && y < 0.7)) ? 0.13 : 0.04;
}

/* S02: strips in parallel carry dT sum k_j H_j / L, with the same linear profile in each. */
static void test_parallel_strips(void)
{
    static const int grids[2][2] = {{20, 50}, {40, 100}};
    static double k[NX * NY], t[NX * NY];
    const double L = 0.2, H = 1.0, th = 20, tc = 0;
    const double want = (th - tc) * (0.13 * 0.2 + 0.04 * 0.8) / L;
    int solved = 0;
    for (int g = 0; g < 2; g++) {
        int nx = grids[g][0], ny = grids[g][1];
        for (int j = 0; j < ny; j++) {
            for (int i = 0; i < nx; i++) {
                k[j * nx + i] = stud_wall((j + 0.5) * H / ny);
            }
        }
        double qh = NAN, qc = NAN;
        fill_nan(t, nx * ny);
        int rc = wall_2d(nx, ny, L, H, k, th, tc, &qh, &qc, t);
        double terr = rc == 0 ? 0 : NAN;
        int finite = isfinite(qh) && isfinite(qc);
        for (int j = 0; j < ny; j++) {
            for (int i = 0; i < nx; i++) {
                double x = (i + 0.5) * L / nx;
                terr = worse(terr, fabs(t[j * nx + i] - (th - (th - tc) * x / L)) / (th - tc));
                finite = finite && isfinite(t[j * nx + i]);
            }
        }
        printf("  %d x %d cells\n", nx, ny);
        CHECK_REL(qh, want, 1e-10);
        CHECK_REL(qc, want, 1e-10);
        CHECK_LE(terr, 1e-10);
        solved += rc == 0 && finite;
    }
    CHECK(solved == 2);
}

/* The thermal bridge of S03: concrete, a steel stud beside insulation, concrete. */
static double bridge_wall(double x, double y)
{
    if (x < 0.1 || x >= 0.2) {
        return 1.0;
    }
    return y < 0.1 ? 50.0 : 0.04;
}

/* S03: the heat rate between the adiabatic-plane and isothermal-plane networks, heat in equal to
 * heat out, and a change that shrinks as the grid is refined. */
static void test_series_parallel_bounds(void)
{
    static double k[NX * NY], t[NX * NY];
    const double L = 0.3, H = 1.0, dt = 20;
    const double qa = dt * (0.1 / (0.1 / 1 + 0.1 / 50 + 0.1 / 1) + 0.9 / (0.1 / 1 + 0.1 / 0.04 + 0.1 / 1));
    const double qi = dt / (0.1 / (1 * H) + 0.1 / (50 * 0.1 + 0.04 * 0.9) + 0.1 / (1 * H));
    double rate[4], balance = 0;
    int solved = 0, inside = 0;
    for (int g = 0; g < 4; g++) {
        int m = 2 << g, nx = 3 * m, ny = 10 * m;
        for (int j = 0; j < ny; j++) {
            for (int i = 0; i < nx; i++) {
                k[j * nx + i] = bridge_wall((i + 0.5) * L / nx, (j + 0.5) * H / ny);
            }
        }
        double qh = NAN, qc = NAN;
        fill_nan(t, nx * ny);
        int rc = wall_2d(nx, ny, L, H, k, dt, 0, &qh, &qc, t);
        int finite = isfinite(qh) && isfinite(qc);
        for (int c = 0; c < nx * ny; c++) {
            finite = finite && isfinite(t[c]);
        }
        rate[g] = qh;
        balance = worse(balance, fabs(qh - qc) / fabs(qh));
        inside += qa < qh && qh < qi;
        printf("  m = %2d (%d x %d cells): Q' = %.6f W/m, between %.6f and %.6f\n", m, nx, ny, qh, qa,
               qi);
        solved += rc == 0 && finite;
    }
    double d1 = fabs(rate[1] - rate[0]), d2 = fabs(rate[2] - rate[1]), d3 = fabs(rate[3] - rate[2]);
    printf("  changes between grids: %.3e, %.3e, %.3e\n", d1, d2, d3);
    CHECK(inside == 4);
    CHECK_LE(balance, 1e-10);
    CHECK(d2 < d1 && d3 < d2);
    CHECK(solved == 4);
}

/* S03: bad walls are refused while the walls of the other tests are solved. */
static void test_rejects_bad_walls(void)
{
    static double k[4], t[4];
    const Layer one[1] = {{0.1, 1.0}};
    const Fluid air = {10, 20}, out = {25, 0};
    double q, faces[MAXL + 1];
    int refused = 0, solved = 0;
    refused += wall_series(one, 0, air, out, 5, &q, faces) == -1;
    refused += wall_series((const Layer[]){{0, 1.0}}, 1, air, out, 5, &q, faces) == -1;
    refused += wall_series((const Layer[]){{0.1, -1.0}}, 1, air, out, 5, &q, faces) == -1;
    refused += wall_series(one, 1, (Fluid){-1, 20}, out, 5, &q, faces) == -1;
    refused += wall_series(one, 1, (Fluid){10, NAN}, out, 5, &q, faces) == -1;
    refused += wall_series(one, 1, air, out, 0, &q, faces) == -1;
    for (int c = 0; c < 4; c++) {
        k[c] = 1.0;
    }
    refused += wall_2d(0, 2, 0.1, 1.0, k, 20, 0, &q, &q, t) == -1;
    refused += wall_2d(2, 2, 0.1, 0.0, k, 20, 0, &q, &q, t) == -1;
    k[3] = 0;
    refused += wall_2d(2, 2, 0.1, 1.0, k, 20, 0, &q, &q, t) == -1;
    k[3] = 1.0;
    static const int cells[] = {1, 7, 50};
    for (int w = 0; w < 3; w++) {
        for (int c = 0; c < 3; c++) {
            q = NAN;
            solved += wall_series(walls[w].layers, walls[w].count, walls[w].inside,
                                  walls[w].outside, cells[c], &q, faces) == 0 &&
                      isfinite(q);
        }
    }
    double qh = NAN, qc = NAN;
    solved += wall_2d(2, 2, 0.1, 1.0, k, 20, 0, &qh, &qc, t) == 0 && fabs(qh - 200) < 1e-9;
    printf("  %d of 9 bad walls refused, %d of 10 walls solved\n", refused, solved);
    CHECK(solved == 10);
    /* Refusing everything is not a model, so the refusals count only with the good walls solved. */
    CHECK(refused == 9 && solved == 10);
}

int main(void)
{
    RUN(test_series_layers);
    RUN(test_parallel_strips);
    RUN(test_series_parallel_bounds);
    RUN(test_rejects_bad_walls);
    RUN(test_worse_keeps_nan);
    CHECK_DONE();
}
