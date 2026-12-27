# 6. Brayton cycle efficiency

A gas turbine compresses air, heats it at constant pressure and lets it expand. In the ideal cycle the efficiency depends on the pressure ratio alone, not on how hot the gas becomes; in a real one the losses of the machines change that. The model follows the gas through the machines in small steps of the pressure and knows nothing of the closed form it is compared with. Every measured number quoted here is taken from the output of `make test` or from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S12 — The ideal cycle

**Statement.** A gas with $\gamma = c_p / c_v$ is compressed without loss from $T_1$ by the pressure ratio $r$ to $T_2$, heated at constant pressure to $T_3$, expanded without loss to $T_4$ and cooled at constant pressure to $T_1$. Then

$$\frac{T_2}{T_1} = \frac{T_3}{T_4} = r^{(\gamma - 1)/\gamma}, \qquad \eta = 1 - \frac{T_4 - T_1}{T_3 - T_2} = 1 - r^{-(\gamma - 1)/\gamma} .$$

![Efficiency of the ideal cycle for three gases](figures/brayton-ideal.svg)

*Figure: $\eta$ from `brayton_simulate` (dots) and from `brayton_ideal_efficiency` (lines) against the pressure ratio.*

**Assumptions and where they break.** Ideal gas with constant specific heats, no pressure loss in the heater, heat supplied from outside. The specific heats of air rise by about 15 % up to 1300 K, and burning fuel adds mass and changes the gas, so real figures are lower than $\gamma = 1.4$ suggests.

**Derivation outline.** Without heat and loss $c_p\,\mathrm{d}T = v\,\mathrm{d}p$; with $v = RT/p$ and $R/c_p = (\gamma - 1)/\gamma$ this integrates to $T \propto p^{(\gamma - 1)/\gamma}$. Both machines work between the same pressures, so $T_4/T_1 = T_3/T_2$, and the quotient of the heats is $T_1/T_2$. See Çengel and Boles, *Thermodynamics*, section 9-8, and Moran and Shapiro, *Fundamentals of Engineering Thermodynamics*, section 9.6.

**Code.** `brayton_simulate` in `src/brayton.c` integrates $c_p\,\mathrm{d}T = v\,\mathrm{d}p$ by the Runge–Kutta method and takes the efficiency from the works and heats; `brayton_ideal_efficiency` is the closed form.

**Check.** `test_brayton_ideal`: for $\gamma$ = 1.3, 1.4 and 5/3 and six ratios from 1.5 to 40, simulated in 4000 steps, the efficiency is that of the formula to $10^{-8}$ (relative). `test_brayton_order`: the error falls with the fourth power of the step. `test_brayton_temperatures`: other temperatures and another $c_p$ leave the efficiency unchanged to $10^{-12}$, and the heats and works balance. `test_brayton_refusals`: impossible cycles are refused.

## S13 — Losses and the best pressure ratio

**Statement.** With the isentropic efficiencies $\eta_c$ and $\eta_t$ and $\rho = r^{(\gamma - 1)/\gamma}$, the net work and the heat supplied per kilogram are

$$\frac{w}{c_p} = \eta_t T_3 \Big(1 - \frac{1}{\rho}\Big) - \frac{T_1(\rho - 1)}{\eta_c}, \qquad \frac{q_{in}}{c_p} = T_3 - T_1 - \frac{T_1(\rho - 1)}{\eta_c} .$$

The net work is greatest at

$$\rho^2 = \eta_c \eta_t \frac{T_3}{T_1}, \qquad r_{best} = \Big(\eta_c \eta_t \frac{T_3}{T_1}\Big)^{\gamma / (2(\gamma - 1))},$$

and no ratio gives net work when $\eta_c \eta_t T_3 \le T_1$.

![Net work against the pressure ratio](figures/brayton-work.svg)

*Figure: net work of air between 300 K and 1700 K from `brayton_simulate`, without losses and with $\eta_c = 0.80$, $\eta_t = 0.85$; the dots are at `brayton_best_ratio`.*

**Assumptions and where they break.** Those of S12 apart from the losses in the machines. The ratio of the greatest work is not that of the greatest efficiency: without losses the efficiency keeps rising with $r$ while the work per kilogram falls.

**Derivation outline.** The real temperature changes are $1/\eta_c$ and $\eta_t$ times the ideal ones. Set $\mathrm{d}w/\mathrm{d}\rho = c_p(\eta_t T_3/\rho^2 - T_1/\eta_c)$ to zero. References as in S12.

**Code.** `brayton_simulate` and `brayton_best_ratio` in `src/brayton.c`.

**Check.** `test_brayton_losses`: for the gases and ratios of S12 with $\eta_c = 0.80$ and $\eta_t = 0.85$ between 300 K and 1700 K, work and efficiency agree with the closed forms to $10^{-8}$ of the heat supplied, and each efficiency is below the ideal one. (The ratio 40 with $\gamma = 5/3$ is refused, since the compressor alone passes 1700 K.) `test_brayton_best_ratio`: among 401 simulated cycles from 0.8 to 1.2 of $r_{best}$, the one with the most work is within 0.15 % of $r_{best}$, with and without losses.
