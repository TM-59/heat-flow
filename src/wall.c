/* Steady conduction through composite walls by the finite-volume method. */
#include "wall.h"

#include <math.h>
#include <stdlib.h>

static int positive(double v)
{
    return isfinite(v) && v > 0;
}

/* The conductance per unit area between a fluid and the centre of a boundary cell of width dx and
 * conductivity k: the film 1/h in series with half the cell; h = INFINITY holds the surface. */
static double film(double h, double dx, double k)
{
    return 1 / (1 / h + dx / (2 * k));
}

int wall_series(const Layer *layers, int count, Fluid inside, Fluid outside, int cells, double *q,
                double *t_faces)
{
    if (!layers || !q || !t_faces || count < 1 || cells < 1 || !isfinite(inside.t) ||
        !isfinite(outside.t) || !(inside.h >= 0) || !(outside.h >= 0) ||
        (inside.h == 0 && outside.h == 0)) {
        return -1;
    }
    for (int j = 0; j < count; j++) {
        if (!positive(layers[j].thickness) || !positive(layers[j].conductivity)) {
            return -1;
        }
    }
    int n = count * cells;
    double *buf = malloc(5 * (size_t)n * sizeof *buf);
    if (!buf) {
        return -1;
    }
    /* Row c: -west T_{c-1} + diag T_c - east T_{c+1} = rhs. */
    double *west = buf, *diag = buf + n, *east = buf + 2 * n, *rhs = buf + 3 * n, *t = buf + 4 * n;
    for (int c = 0; c < n; c++) {
        west[c] = east[c] = rhs[c] = 0;
    }
    for (int c = 0; c + 1 < n; c++) {
        const Layer *p = &layers[c / cells], *e = &layers[(c + 1) / cells];
        double dp = p->thickness / cells, de = e->thickness / cells;
        double g = 1 / (dp / (2 * p->conductivity) + de / (2 * e->conductivity));
        east[c] = g;
        west[c + 1] = g;
    }
    const Layer *first = &layers[0], *last = &layers[count - 1];
    double gi = film(inside.h, first->thickness / cells, first->conductivity);
    double go = film(outside.h, last->thickness / cells, last->conductivity);
    for (int c = 0; c < n; c++) {
        diag[c] = west[c] + east[c];
    }
    diag[0] += gi;
    rhs[0] += gi * inside.t;
    diag[n - 1] += go;
    rhs[n - 1] += go * outside.t;
    /* Thomas algorithm: forward elimination, then back substitution. */
    for (int c = 1; c < n; c++) {
        if (!(diag[c - 1] > 0)) {
            free(buf);
            return -1;
        }
        double f = west[c] / diag[c - 1];
        diag[c] -= f * east[c - 1];
        rhs[c] += f * rhs[c - 1];
    }
    if (!(diag[n - 1] > 0)) {
        free(buf);
        return -1;
    }
    t[n - 1] = rhs[n - 1] / diag[n - 1];
    for (int c = n - 2; c >= 0; c--) {
        t[c] = (rhs[c] + east[c] * t[c + 1]) / diag[c];
    }
    /* The flux through the inside film, then the face temperatures from each cell centre. */
    double flux = gi * (inside.t - t[0]);
    for (int j = 0; j < count; j++) {
        /* Inner face of layer j, half a cell behind the centre of its first cell. */
        double half = layers[j].thickness / cells / 2 / layers[j].conductivity;
        t_faces[j] = t[j * cells] + flux * half;
    }
    t_faces[count] = t[n - 1] - flux * (last->thickness / cells / 2 / last->conductivity);
    *q = flux;
    free(buf);
    return 0;
}

int wall_2d(int nx, int ny, double thickness, double height, const double *k, double t_hot,
            double t_cold, double *q_hot, double *q_cold, double *t)
{
    if (nx < 1 || ny < 1 || !positive(thickness) || !positive(height) || !k || !q_hot ||
        !q_cold || !t || !isfinite(t_hot) || !isfinite(t_cold)) {
        return -1;
    }
    int n = nx * ny;
    for (int c = 0; c < n; c++) {
        if (!positive(k[c])) {
            return -1;
        }
    }
    double dx = thickness / nx, dy = height / ny;
    /* Cell (i, j) is unknown c = j nx + i; its neighbours lie within nx of the diagonal, so the
     * matrix is stored as a band: a[c * w + (col - c + nx)], w = 2 nx + 1. */
    int w = 2 * nx + 1;
    double *a = calloc((size_t)n * (size_t)w, sizeof *a);
    double *b = calloc((size_t)n, sizeof *b);
    if (!a || !b) {
        free(a);
        free(b);
        return -1;
    }
#define A(r, col) a[(size_t)(r) * (size_t)w + (size_t)((col) - (r) + nx)]
    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) {
            int c = j * nx + i;
            if (i + 1 < nx) {
                double g = dy / (dx / (2 * k[c]) + dx / (2 * k[c + 1]));
                A(c, c) += g;
                A(c + 1, c + 1) += g;
                A(c, c + 1) -= g;
                A(c + 1, c) -= g;
            }
            if (j + 1 < ny) {
                double g = dx / (dy / (2 * k[c]) + dy / (2 * k[c + nx]));
                A(c, c) += g;
                A(c + nx, c + nx) += g;
                A(c, c + nx) -= g;
                A(c + nx, c) -= g;
            }
        }
        int west = j * nx, east = j * nx + nx - 1;
        double gw = 2 * k[west] * dy / dx, ge = 2 * k[east] * dy / dx;
        A(west, west) += gw;
        b[west] += gw * t_hot;
        A(east, east) += ge;
        b[east] += ge * t_cold;
    }
    /* Banded Gaussian elimination without pivoting: the matrix is symmetric and diagonally
     * dominant, so every pivot is positive. */
    int rc = 0;
    for (int p = 0; p < n && rc == 0; p++) {
        double piv = A(p, p);
        if (!(piv > 0)) {
            rc = -1;
            break;
        }
        int end = p + nx < n ? p + nx : n - 1;
        for (int r = p + 1; r <= end; r++) {
            double f = A(r, p) / piv;
            if (f != 0) {
                for (int col = p; col <= end; col++) {
                    A(r, col) -= f * A(p, col);
                }
                b[r] -= f * b[p];
            }
        }
    }
    if (rc == 0) {
        for (int r = n - 1; r >= 0; r--) {
            double s = b[r];
            int end = r + nx < n ? r + nx : n - 1;
            for (int col = r + 1; col <= end; col++) {
                s -= A(r, col) * t[col];
            }
            t[r] = s / A(r, r);
        }
        double qh = 0, qc = 0;
        for (int j = 0; j < ny; j++) {
            int west = j * nx, east = j * nx + nx - 1;
            qh += 2 * k[west] * dy / dx * (t_hot - t[west]);
            qc += 2 * k[east] * dy / dx * (t[east] - t_cold);
        }
        *q_hot = qh;
        *q_cold = qc;
    }
#undef A
    free(a);
    free(b);
    return rc;
}
