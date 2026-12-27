/* Straight fins of constant cross-section by the finite-volume method. */
#include "fin.h"

#include <math.h>
#include <stdlib.h>

static int positive(double v)
{
    return isfinite(v) && v > 0;
}

int fin_solve(const Fin *fin, double theta_base, int cells, double *q, double *theta)
{
    if (!fin || !q || !theta || cells < 1 || !isfinite(theta_base) || !positive(fin->length) ||
        !positive(fin->area) || !positive(fin->perimeter) || !positive(fin->conductivity) ||
        !isfinite(fin->h) || fin->h < 0 || !isfinite(fin->h_tip) || fin->h_tip < 0) {
        return -1;
    }
    double *upper = malloc((size_t)cells * sizeof *upper);
    if (!upper) {
        return -1;
    }
    const double dx = fin->length / cells, g = fin->conductivity * fin->area / dx;
    const double side = fin->h * fin->perimeter * dx, film = fin->h_tip * fin->area;
    const double base = 2 * g, tip = film > 0 ? 1 / (1 / film + 1 / (2 * g)) : 0;
    /* Thomas algorithm; the matrix is diagonally dominant, so no pivot vanishes. */
    for (int i = 0; i < cells; i++) {
        double left = i == 0 ? base : g, right = i == cells - 1 ? tip : g;
        double diag = left + right + side, rhs = i == 0 ? base * theta_base : 0;
        if (i > 0) {
            diag -= g * upper[i - 1];
            rhs += g * theta[i - 1];
        }
        upper[i] = g / diag;
        theta[i] = rhs / diag;
    }
    for (int i = cells - 2; i >= 0; i--) {
        theta[i] += upper[i] * theta[i + 1];
    }
    free(upper);
    *q = base * (theta_base - theta[0]);
    return 0;
}

double fin_efficiency(const Fin *fin, int cells)
{
    double q, *theta = cells > 0 ? malloc((size_t)cells * sizeof *theta) : NULL, eta = NAN;
    if (theta && fin_solve(fin, 1, cells, &q, theta) == 0) {
        double ideal = fin->h * fin->perimeter * fin->length + fin->h_tip * fin->area;
        eta = ideal > 0 ? q / ideal : NAN;
    }
    free(theta);
    return eta;
}
