/* The simple steam power cycle of Rankine. */
#ifndef RANKINE_H
#define RANKINE_H

#include "steam.h"

typedef struct {
    double p_boiler, p_condenser; /* Pa, p_condenser < p_boiler */
    double t_inlet;               /* turbine inlet, K; 0 for dry saturated vapour */
    double eta_turbine, eta_pump; /* isentropic efficiencies in (0, 1]; 1 for the ideal cycle */
} RankineCycle;

typedef struct {
    /* Turbine inlet and outlet, condenser outlet (boiling liquid), boiler inlet. */
    Steam state[4];
    double work_turbine, work_pump; /* J/kg, both positive */
    double heat_in, heat_out;       /* J/kg, both positive */
    double efficiency;              /* (work_turbine - work_pump) / heat_in */
} RankineResult;

/* Returns 0, or -1 for bad arguments, an inlet below the boiling temperature or a state outside the
 * ranges of steam.h. */
int rankine(const RankineCycle *cycle, RankineResult *result);

#endif
