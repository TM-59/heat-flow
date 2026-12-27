# 5. Rankine cycle efficiency

Most electricity from heat comes out of a loop of water: pumped to a high pressure, boiled, expanded through a turbine and condensed. How much of the heat becomes work follows from the enthalpies at four points, which come from a steam table. The model has the steam table built in, as the equations of the IAPWS Industrial Formulation 1997, and computes the cycle from the pressures and the inlet temperature. Every measured number quoted here is taken from the output of `make test` or from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S10 — The ideal cycle

**Statement.** Steam enters the turbine in the state 1, leaves it at the condenser pressure in the state 2, is condensed to boiling liquid, 3, and pumped to the boiler pressure, 4. Per kilogram

$$w_t = h_1 - h_2, \quad w_p = h_4 - h_3, \quad q_{in} = h_1 - h_4, \qquad \eta = \frac{w_t - w_p}{q_{in}} = 1 - \frac{h_2 - h_3}{h_1 - h_4},$$

and in the ideal cycle turbine and pump keep the entropy, $s_2 = s_1$ and $s_4 = s_3$. A lower condenser pressure, a hotter inlet and a higher boiler pressure all raise $\eta$; it stays below Carnot's $1 - T_3 / T_1$ because the water is heated from $T_4$ on.

![An ideal Rankine cycle in the T-s diagram](figures/rankine-ts.svg)

*Figure: the ideal cycle between 3 MPa, 350 °C and 10 kPa from `rankine`, with the boiling line from `steam_saturated` (drawn up to 16.5 MPa).*

**Assumptions and where they break.** Steady flow; no pressure drop in boiler, condenser and pipes; kinetic and potential energy neglected. The equations of the steam table cover liquid up to 623.15 K and vapour up to 1073.15 K without the region around the critical point, so the boiler pressure is limited to 16.5 MPa here. A turbine wears when the steam at its end holds much more than 10 % water, which is why real plants superheat and reheat.

**Derivation outline.** The first law for steady flow through each part gives the works and heats as differences of $h$; the second law for a reversible adiabatic machine gives constant $s$. $h$ and $s$ follow from the Gibbs function $g(p, T)$ of the formulation: $h = g - T\,\partial g/\partial T$, $s = -\partial g/\partial T$. See Çengel and Boles, *Thermodynamics*, chapter 10, Moran and Shapiro, *Fundamentals of Engineering Thermodynamics*, chapter 8, and IAPWS R7-97(2012).

**Code.** `rankine` in `src/rankine.c`; the states come from `steam_saturated`, `steam_state` and `steam_at_entropy` in `src/steam.c`.

**Check.** `test_rankine_examples`: five ideal cycles from the worked examples of the two textbooks (3 MPa and 350 °C to 75 kPa; 3 MPa and 350 °C, 3 MPa and 600 °C, 15 MPa and 600 °C to 10 kPa; saturated vapour at 8 MPa to 8 kPa): the efficiency is the printed one, 0.260, 0.334, 0.373, 0.430 and 0.371, within 0.001. Measured: 0.2602, 0.3344, 0.3726, 0.4303, 0.3708. (The printed values for 75 kPa and for 8 MPa were looked up in published solutions of the examples; the three for 10 kPa are quoted from memory of the textbook.) `test_rankine_states`: the enthalpies of the last cycle are the printed ones within 1 kJ/kg. `test_rankine_balance`: $q_{in} - q_{out} = w_t - w_p$ to $10^{-12}$, constant entropy in the ideal machines, and less than Carnot's efficiency. `test_rankine_refusals`: a condenser above the boiler, an inlet below the boiling point, bad efficiencies and pressures beyond the range are refused. The steam table itself is checked by `tests/test_steam.c` against the values the release prints for that purpose.

## S11 — Losses in the turbine and the pump

**Statement.** With the isentropic efficiencies $\eta_t$ and $\eta_p$, and $2s$, $4s$ the states of the ideal machines,

$$h_1 - h_2 = \eta_t (h_1 - h_{2s}), \qquad h_4 - h_3 = \frac{h_{4s} - h_3}{\eta_p} .$$

The entropy rises in both machines, and the efficiency falls nearly in proportion to $\eta_t$, since the pump needs only about 1 % of the work of the turbine.

![Efficiency against the boiler pressure](figures/rankine-pressure.svg)

*Figure: the efficiency from `rankine` for a condenser at 10 kPa: turbine inlet at 600 °C, at 400 °C, and at 400 °C with $\eta_t = \eta_p = 0.85$.*

**Assumptions and where they break.** Those of S10, except that the machines lose; they are still adiabatic. $\eta_t$ is not a constant of a turbine but changes with its load and with the water in the steam.

**Derivation outline.** Definition of the isentropic efficiency; references as in S10.

**Code.** `rankine` in `src/rankine.c` uses the ideal machines first and `steam_at_enthalpy` for the real states.

**Check.** `test_rankine_examples`: the cycle of saturated vapour at 8 MPa with both efficiencies 0.85 has the printed 0.314 within 0.001. Measured: 0.3144. `test_rankine_losses`: against the ideal cycle, the turbine gives 0.85 times and the pump takes 1/0.85 times the work, to $10^{-10}$.
