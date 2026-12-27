/* Transient conduction in a plane slab, and the lumped capacitance model. */
#include "transient.h"

double biot_number(const Slab *slab)
{
    return 0 * slab->h;
}

int slab_cool(const Slab *slab, int cells, double dt, int steps, double *theta)
{
    (void)slab, (void)cells, (void)dt, (void)steps, (void)theta;
    return -1;
}

double lumped_cooling(double h, double area, double density, double volume, double heat_capacity,
                      double theta0, double t)
{
    (void)area, (void)density, (void)volume, (void)heat_capacity, (void)theta0, (void)t;
    return 0 * h;
}
