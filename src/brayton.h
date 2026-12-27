/* The gas turbine cycle of Brayton with an ideal gas of constant specific heats. */
#ifndef BRAYTON_H
#define BRAYTON_H

typedef struct {
    double cp, gamma;                   /* J/(kg K) > 0; c_p / c_v > 1 */
    double t_inlet, t_turbine;          /* compressor and turbine inlet, K */
    double ratio;                       /* pressure ratio > 1 */
    double eta_compressor, eta_turbine; /* isentropic efficiencies in (0, 1] */
} BraytonCycle;

typedef struct {
    double t[4]; /* K: inlet, after the compressor, before the turbine, after the turbine */
    double work_compressor, work_turbine, heat_in, heat_out; /* J/kg, positive */
    double efficiency; /* (work_turbine - work_compressor) / heat_in; negative if the losses win */
} BraytonResult;

/* Follows the gas through the cycle: c_p dT = v dp with v = R T / p is integrated in compressor and
 * turbine in `steps` >= 1 equal steps of the pressure by the fourth-order Runge-Kutta method.
 * Returns 0, or -1 for bad arguments or when the compressor alone reaches t_turbine. */
int brayton_simulate(const BraytonCycle *cycle, int steps, BraytonResult *result);

/* 1 - ratio^(-(gamma - 1) / gamma). NaN for gamma <= 1 or ratio < 1. */
double brayton_ideal_efficiency(double gamma, double ratio);

/* The pressure ratio with the most net work per kilogram. NaN for bad arguments, or when no ratio
 * above 1 gives net work. The field `ratio` is not used. */
double brayton_best_ratio(const BraytonCycle *cycle);

#endif
