/* Transient conduction in a plane slab, and the lumped capacitance model. */
#ifndef TRANSIENT_H
#define TRANSIENT_H

/* A slab of the thickness 2 L in a fluid on both sides, from its middle (x = 0) to its face. */
typedef struct {
    double half_thickness; /* L > 0, m */
    double conductivity;   /* k > 0, W/(m K) */
    double density;        /* rho > 0, kg/m^3 */
    double heat_capacity;  /* c > 0, J/(kg K) */
    double h;              /* film coefficient >= 0, W/(m^2 K) */
} Slab;

/* h L / k, the Biot number; NaN for a slab out of range. */
double biot_number(const Slab *slab);

/* Advance the temperatures theta[0 .. cells - 1] above the fluid (cell centres, from the middle to
 * the face) by steps time steps of dt seconds with the Crank-Nicolson method on equal cells.
 * Returns 0, or -1 when a property, cells, steps or dt is out of range or memory runs out. */
int slab_cool(const Slab *slab, int cells, double dt, int steps, double *theta);

/* The temperature above the fluid at time t of a body of the given volume and surface that is
 * uniform inside, theta0 at t = 0: theta0 exp(-h area t / (density volume heat_capacity)). NaN for
 * bad arguments. */
double lumped_cooling(double h, double area, double density, double volume, double heat_capacity,
                      double theta0, double t);

#endif
