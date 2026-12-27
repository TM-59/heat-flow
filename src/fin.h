/* Straight fins of constant cross-section by the finite-volume method. */
#ifndef FIN_H
#define FIN_H

typedef struct {
    double length;       /* L > 0, m */
    double area;         /* cross-section A > 0, m^2 */
    double perimeter;    /* P > 0, m */
    double conductivity; /* k > 0, W/(m K) */
    double h;            /* film coefficient on the sides >= 0, W/(m^2 K) */
    double h_tip;        /* film coefficient on the tip >= 0, W/(m^2 K); 0 insulates it */
} Fin;

/* Steady conduction along the fin on cells equal cells, the base held theta_base kelvin above the
 * fluid. Writes the heat rate *q through the base (W) and the temperatures above the fluid at the
 * cell centres, theta[0 .. cells - 1], from the base to the tip. Returns 0, or -1 when cells < 1, a
 * property is out of range, theta_base is not finite or memory runs out. */
int fin_solve(const Fin *fin, double theta_base, int cells, double *q, double *theta);

/* The heat rate over that of a fin at the base temperature everywhere, h (P L) theta_base plus
 * h_tip A theta_base for the tip, from the solution on cells cells. NaN for bad arguments or a fin
 * that gives off no heat. */
double fin_efficiency(const Fin *fin, int cells);

#endif
