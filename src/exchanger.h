/* Heat exchangers by the effectiveness-NTU method and by the log mean temperature difference. */
#ifndef EXCHANGER_H
#define EXCHANGER_H

typedef enum {
    HX_PARALLEL,   /* both streams in the same direction */
    HX_COUNTER,    /* opposite directions */
    HX_SHELL_TUBE, /* one shell pass, two (or 4, 6, ..) tube passes */
    HX_KINDS
} ExchangerKind;

typedef struct {
    double c_hot, c_cold; /* heat capacity rates (mass flow times c_p) > 0, W/K */
    double ua;            /* overall conductance U A > 0, W/K */
    double t_hot, t_cold; /* inlet temperatures, t_hot >= t_cold */
} Exchanger;

/* The heat rate over the largest possible one for ntu = U A / C_min >= 0 and cr = C_min / C_max in
 * [0, 1]. NaN for bad arguments. */
double hx_effectiveness(ExchangerKind kind, double ntu, double cr);

/* The heat rate (W) by the effectiveness-NTU method. NaN for bad arguments. */
double hx_duty_ntu(ExchangerKind kind, const Exchanger *x);

/* U A F dT_lm, the heat rate (W) that the surface transfers when the outlet temperatures are those
 * of the heat rate q: the log mean temperature difference dT_lm of the parallel or counterflow
 * arrangement, with the correction F for HX_SHELL_TUBE on the counterflow one. 0 when no surface
 * could bring the outlets to q; NaN for bad arguments or q outside 0 .. C_min (t_hot - t_cold). */
double hx_surface_rate(ExchangerKind kind, const Exchanger *x, double q);

/* The heat rate (W) by the log mean temperature difference: the q with hx_surface_rate(q) = q, by
 * bisection. NaN for bad arguments. */
double hx_duty_lmtd(ExchangerKind kind, const Exchanger *x);

#endif
