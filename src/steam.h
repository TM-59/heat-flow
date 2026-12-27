/* Water and steam by the IAPWS Industrial Formulation 1997 (IF97), regions 1, 2 and 4. */
#ifndef STEAM_H
#define STEAM_H

typedef struct {
    double p; /* pressure, Pa */
    double t; /* temperature, K */
    double v; /* specific volume, m^3/kg */
    double h; /* specific enthalpy, J/kg */
    double s; /* specific entropy, J/(kg K) */
    double x; /* mass fraction of vapour: 0 for liquid, 1 for vapour */
} Steam;

/* The pressure at which water boils at t = 273.15 .. 647.096 K, and the temperature at which it
 * boils at p = 611.213 Pa .. 22.064 MPa. NaN outside. */
double steam_saturation_pressure(double t);
double steam_saturation_temperature(double p);

/* The state at p (above 0, up to 100 MPa) and t: liquid up to 623.15 K (region 1) or vapour up to
 * 1073.15 K (region 2). Returns 0, or -1 outside, near and above the critical point included. */
int steam_state(double p, double t, Steam *state);

/* Boiling liquid and dry vapour at p = 611.213 Pa .. 16.529 MPa. Returns 0 or -1. */
int steam_saturated(double p, Steam *liquid, Steam *vapour);

/* The state at p (range as steam_saturated) with the entropy s or the enthalpy h: liquid, a mixture
 * or vapour. Returns 0, or -1 when there is none within the ranges of steam_state. */
int steam_at_entropy(double p, double s, Steam *state);
int steam_at_enthalpy(double p, double h, Steam *state);

#endif
