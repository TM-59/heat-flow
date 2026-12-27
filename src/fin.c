/* Straight fins of constant cross-section by the finite-volume method. */
#include "fin.h"

int fin_solve(const Fin *fin, double theta_base, int cells, double *q, double *theta)
{
    (void)fin, (void)theta_base, (void)cells, (void)q, (void)theta;
    return -1;
}

double fin_efficiency(const Fin *fin, int cells)
{
    (void)fin;
    return 0 * cells;
}
