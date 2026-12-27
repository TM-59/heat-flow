# 4. Heat exchangers by LMTD and ε-NTU

Two streams pass heat to each other through a wall. If all four temperatures are known, the mean temperature difference gives the surface needed; if the surface is known and the outlets are not, the effectiveness gives the heat directly. Both follow from the same balance, so they have to agree, and the model computes the heat both ways. Every measured number quoted here is taken from the output of `make test` or from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S08 — Effectiveness and the number of transfer units

**Statement.** With the heat capacity rates $C = \dot m c_p$ of the streams, $C_r = C_\min / C_\max$ and $NTU = UA / C_\min$, the heat rate is $Q = \varepsilon\, C_\min (T_{h,in} - T_{c,in})$ with

| Arrangement | $\varepsilon$ |
|---|---|
| parallel flow | $\dfrac{1 - e^{-NTU(1 + C_r)}}{1 + C_r}$ |
| counterflow | $\dfrac{1 - e^{-NTU(1 - C_r)}}{1 - C_r e^{-NTU(1 - C_r)}}$, and $\dfrac{NTU}{1 + NTU}$ for $C_r = 1$ |
| one shell pass, two tube passes | $2\Big/\left(1 + C_r + D\,\dfrac{1 + e^{-NTU\,D}}{1 - e^{-NTU\,D}}\right)$, $D = \sqrt{1 + C_r^2}$ |

For $C_r = 0$, a stream that boils or condenses, all three are $1 - e^{-NTU}$.

![Effectiveness of three arrangements](figures/hx-effectiveness.svg)

*Figure: $\varepsilon$ from `hx_effectiveness` against $NTU$ for $C_r = 1$, and the common curve for $C_r = 0$.*

**Assumptions and where they break.** Steady state, no loss to the surroundings, constant $U$ and $c_p$, streams mixed across the flow, no conduction along the wall. $U$ changes along real exchangers with the viscosity and falls over the years as the surface fouls.

**Derivation outline.** The difference $\Delta = T_h - T_c$ obeys $\mathrm{d}\Delta = -U\Delta\,(1/C_h \pm 1/C_c)\,\mathrm{d}A$, plus for parallel flow and minus for counterflow; integrate over $A$ and eliminate the outlet temperatures with $Q = C_h(T_{h,in} - T_{h,out}) = C_c(T_{c,out} - T_{c,in})$. For the shell see Kays and London, *Compact Heat Exchangers*, chapter 2, and Incropera, DeWitt, Bergman and Lavine, *Fundamentals of Heat and Mass Transfer*, section 11.4, table 11.3.

**Code.** `hx_effectiveness` and `hx_duty_ntu` in `src/exchanger.c`.

**Check.** `test_hx_streams`: for parallel flow and counterflow, six $NTU$ from 0.1 to 5 and six $C_r$ from 0.05 to 1, the equations of both streams, integrated in the test from the hot inlet by the Runge–Kutta method in 2000 steps, end on the temperatures that $Q$ implies within $10^{-9}$ of the inlet difference. `test_hx_limits`: the limits $C_r = 0$, $C_r = 1$ and large $NTU$ to $10^{-12}$; the counterflow is better than the shell and tubes, those better than parallel flow. `test_hx_refusals`: bad exchangers are refused. Measured: outlets within $8.3 \times 10^{-14}$.

## S09 — The log mean temperature difference gives the same heat

**Statement.** With $\Delta_1$ and $\Delta_2$ the temperature differences at the two ends,

$$Q = UA\,F\,\Delta T_{lm}, \qquad \Delta T_{lm} = \frac{\Delta_1 - \Delta_2}{\ln(\Delta_1 / \Delta_2)},$$

with $F = 1$ for parallel flow and counterflow. For one shell pass and two tube passes $\Delta T_{lm}$ is that of counterflow and, with $P = Q / \big(C_c(T_{h,in} - T_{c,in})\big)$, $R = C_c / C_h$ and $S = \sqrt{R^2 + 1}$,

$$F = \frac{S}{R - 1}\, \ln\frac{1 - P}{1 - PR} \Bigg/ \ln\frac{2 - P(R + 1 - S)}{2 - P(R + 1 + S)} .$$

The outlets depend on $Q$, so for a given surface this is an equation for $Q$; its solution is the $Q$ of S08.

![Heat the surface transfers against the heat the streams carry](figures/hx-balance.svg)

*Figure: `hx_surface_rate` against the assumed heat rate for the three arrangements ($NTU = 2$, $C_r = 0.5$), the line on which both are equal, and the heat rates of `hx_duty_ntu` (dots).*

**Assumptions and where they break.** Those of S08. For $\Delta_1 = \Delta_2$ the mean is that difference, and for $R = 1$ the first factor of $F$ becomes $S P / (1 - P)$. When $2 - P(R + 1 + S) \le 0$, no surface, however large, brings the shell-and-tube exchanger to that $Q$.

**Derivation outline.** Integrating the equation of S08 gives $\ln(\Delta_1/\Delta_2) = UA(1/C_h \pm 1/C_c)$, and the balances give $\Delta_1 - \Delta_2 = Q(1/C_h \pm 1/C_c)$; divide. $F$ is due to Bowman, Mueller and Nagle, *Transactions of the ASME* 62 (1940) 283–294.

**Code.** `hx_surface_rate` in `src/exchanger.c` evaluates $UA\,F\,\Delta T_{lm}$ for the outlets of an assumed $Q$, and `hx_duty_lmtd` finds by bisection where it equals $Q$. Neither uses the formulas of S08.

**Check.** `test_hx_methods_agree`: for the three arrangements, the $NTU$ and $C_r$ of S08 and either stream having $C_\min$ (216 exchangers) the two heat rates are equal to $10^{-9}$ (relative). Measured: within $4.5 \times 10^{-16}$.
