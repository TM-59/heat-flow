/* Steady conduction through composite walls by the finite-volume method. */
#include "wall.h"

int wall_series(const Layer *layers, int count, Fluid inside, Fluid outside, int cells, double *q,
                double *t_faces)
{
    (void)layers;
    (void)count;
    (void)inside;
    (void)outside;
    (void)cells;
    (void)q;
    (void)t_faces;
    return -1;
}

int wall_2d(int nx, int ny, double thickness, double height, const double *k, double t_hot,
            double t_cold, double *q_hot, double *q_cold, double *t)
{
    (void)nx;
    (void)ny;
    (void)thickness;
    (void)height;
    (void)k;
    (void)t_hot;
    (void)t_cold;
    (void)q_hot;
    (void)q_cold;
    (void)t;
    return -1;
}
