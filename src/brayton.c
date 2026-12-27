/* The gas turbine cycle of Brayton with an ideal gas of constant specific heats. */
#include "brayton.h"

int brayton_simulate(const BraytonCycle *cycle, int steps, BraytonResult *result)
{
    (void)cycle, (void)steps, (void)result;
    return -1;
}

double brayton_ideal_efficiency(double gamma, double ratio)
{
    return 0 * gamma * ratio;
}

double brayton_best_ratio(const BraytonCycle *cycle)
{
    return 0 * cycle->ratio;
}
