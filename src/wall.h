/* Steady conduction through composite walls by the finite-volume method. */
#ifndef WALL_H
#define WALL_H

/* One plane layer of a wall. */
typedef struct {
    double thickness;    /* L > 0, m */
    double conductivity; /* k > 0, W/(m K) */
} Layer;

/* A fluid on one side of a wall. */
typedef struct {
    double h; /* film coefficient >= 0, W/(m^2 K); INFINITY holds the surface at t */
    double t; /* fluid temperature, degrees C */
} Fluid;

/* Steady one-dimensional conduction through count layers in series, from the inside fluid (at
 * x = 0) to the outside fluid, with cells equal cells per layer. Writes the heat flux *q (W/m^2,
 * positive from inside to outside) and the temperatures t_faces[0 .. count] at the inner surface,
 * the interfaces and the outer surface. Returns 0, or -1 when count < 1, cells < 1, a thickness or
 * conductivity is not a positive finite number, a film coefficient is negative or NaN, a
 * temperature is not finite, both film coefficients are 0, or a pivot vanishes. */
int wall_series(const Layer *layers, int count, Fluid inside, Fluid outside, int cells, double *q,
                double *t_faces);

/* Steady two-dimensional conduction through a wall of the given thickness (along x) and height
 * (along y) on nx by ny equal cells, k[j * nx + i] the conductivity of cell i along x and j along
 * y. The face x = 0 is held at t_hot, the face x = thickness at t_cold, the edges y = 0 and
 * y = height are insulated. Writes the heat rates per unit depth through the hot and the cold face
 * (*q_hot, *q_cold, W/m, positive along +x) and the cell temperatures t[j * nx + i]. Returns 0, or
 * -1 when nx < 1, ny < 1, the thickness or height is not a positive finite number, a conductivity
 * is not a positive finite number, a temperature is not finite, or a pivot vanishes. */
int wall_2d(int nx, int ny, double thickness, double height, const double *k, double t_hot,
            double t_cold, double *q_hot, double *q_cold, double *t);

#endif
