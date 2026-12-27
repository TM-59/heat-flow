/* Transient conduction in a plane slab, and the lumped capacitance model. */
#include "transient.h"

#include <math.h>
#include <stdlib.h>

static int positive(double v)
{
    return isfinite(v) && v > 0;
}

static int valid(const Slab *s)
{
    return s && positive(s->half_thickness) && positive(s->conductivity) && positive(s->density) &&
           positive(s->heat_capacity) && isfinite(s->h) && s->h >= 0;
}

double biot_number(const Slab *slab)
{
    return valid(slab) ? slab->h * slab->half_thickness / slab->conductivity : NAN;
}

int slab_cool(const Slab *slab, int cells, double dt, int steps, double *theta)
{
    if (!valid(slab) || cells < 1 || !positive(dt) || steps < 0 || !theta) {
        return -1;
    }
    double *upper = malloc(2 * (size_t)cells * sizeof *upper);
    if (!upper) {
        return -1;
    }
    double *next = upper + cells;
    const double dx = slab->half_thickness / cells;
    /* Half the heat flows of one step over the heat capacity of a cell. */
    const double r = 0.5 * dt / (slab->density * slab->heat_capacity * dx);
    const double g = r * slab->conductivity / dx;
    const double film = slab->h > 0 ? r / (1 / slab->h + dx / (2 * slab->conductivity)) : 0;
    for (int k = 0; k < steps; k++) {
        for (int i = 0; i < cells; i++) {
            double left = i > 0 ? g : 0, right = i < cells - 1 ? g : 0;
            double out = left + right + (i == cells - 1 ? film : 0);
            double rhs = (1 - out) * theta[i] + (i > 0 ? left * theta[i - 1] : 0) +
                         (i < cells - 1 ? right * theta[i + 1] : 0);
            double diag = 1 + out;
            if (i > 0) {
                diag -= left * upper[i - 1];
                rhs += left * next[i - 1];
            }
            upper[i] = right / diag;
            next[i] = rhs / diag;
        }
        theta[cells - 1] = next[cells - 1];
        for (int i = cells - 2; i >= 0; i--) {
            theta[i] = next[i] + upper[i] * theta[i + 1];
        }
    }
    free(upper);
    return 0;
}

double lumped_cooling(double h, double area, double density, double volume, double heat_capacity,
                      double theta0, double t)
{
    if (!isfinite(h) || h < 0 || !positive(area) || !positive(density) || !positive(volume) ||
        !positive(heat_capacity) || !isfinite(theta0) || !isfinite(t) || t < 0) {
        return NAN;
    }
    return theta0 * exp(-h * area * t / (density * volume * heat_capacity));
}
