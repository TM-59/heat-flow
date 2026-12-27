/* The simple steam power cycle of Rankine. */
#include "rankine.h"

int rankine(const RankineCycle *cycle, RankineResult *result)
{
    if (!cycle || !result || !(cycle->p_condenser < cycle->p_boiler) ||
        !(cycle->eta_turbine > 0 && cycle->eta_turbine <= 1) ||
        !(cycle->eta_pump > 0 && cycle->eta_pump <= 1)) {
        return -1;
    }
    Steam s[4], liquid, vapour, ideal;
    if (steam_saturated(cycle->p_boiler, &liquid, &vapour) != 0) {
        return -1;
    }
    s[0] = vapour;
    if (cycle->t_inlet != 0 && (!(cycle->t_inlet > vapour.t) ||
                                steam_state(cycle->p_boiler, cycle->t_inlet, &s[0]) != 0)) {
        return -1;
    }
    if (steam_at_entropy(cycle->p_condenser, s[0].s, &ideal) != 0 ||
        steam_at_enthalpy(cycle->p_condenser, s[0].h - cycle->eta_turbine * (s[0].h - ideal.h), &s[1]) != 0 ||
        steam_saturated(cycle->p_condenser, &s[2], &vapour) != 0 ||
        steam_at_entropy(cycle->p_boiler, s[2].s, &ideal) != 0 ||
        steam_at_enthalpy(cycle->p_boiler, s[2].h + (ideal.h - s[2].h) / cycle->eta_pump, &s[3]) != 0) {
        return -1;
    }
    for (int i = 0; i < 4; i++) {
        result->state[i] = s[i];
    }
    result->work_turbine = s[0].h - s[1].h;
    result->work_pump = s[3].h - s[2].h;
    result->heat_in = s[0].h - s[3].h;
    result->heat_out = s[1].h - s[2].h;
    result->efficiency = (result->work_turbine - result->work_pump) / result->heat_in;
    return 0;
}
