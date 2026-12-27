# Theory handbook

Why the models are correct, from the repository alone: every law and formula the code relies on, each stated in Markdown **with a figure**, its assumptions, a derivation outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: SI units; $x$ runs through the wall from the warm side ($x = 0$) to the cold side ($x = L$), $y$ along its height; $k$ is the thermal conductivity (W/(m K)), $h$ a surface film coefficient (W/(m² K)); a heat flux $q$ (W/m²) or a heat rate per unit depth $Q'$ (W/m) is positive from the warm side to the cold side. A thermal resistance per unit area is $L / k$ for a layer and $1 / h$ for a surface film.
- The reference values are the resistance networks of the engineering texts, written out in the tests independently of `src/wall.c`.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Steady conduction through composite walls](01-composite-wall.md) — layers in series with surface films, strips in parallel, and the bounds on a wall that is neither
2. [Heat transfer from fins](02-fins.md) — how much of a fin is worth its metal: the efficiency, and what the tip adds
3. [Transient conduction and the lumped capacitance model](03-transient-conduction.md) — how a slab cools through, and when one temperature is enough
4. [Heat exchangers by LMTD and ε-NTU](04-heat-exchangers.md) — the same heat rate from the outlet temperatures and from the size of the surface
5. [Rankine cycle efficiency](05-rankine-cycle.md) — a steam power plant from the steam table: ideal, and with losses in turbine and pump
6. [Brayton cycle efficiency](06-brayton-cycle.md) — a gas turbine followed in steps of the pressure: ideal, and with losses

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 layers in series: q = dT / (1/h_i + sum L/k + 1/h_o)"] --> S03["S03 series-parallel wall: between the adiabatic and the isothermal networks; heat in = heat out"]
    S02["S02 strips in parallel: Q' = dT sum k_j H_j / L"] --> S03
    S01 --> S04["S04 fin with an insulated tip: efficiency tanh(mL) / (mL)"]
    S04 --> S05["S05 fin whose tip gives off heat"]
    S06["S06 cooling slab: series in the Biot and Fourier numbers"] --> S07["S07 lumped model: exp(-h A t / (rho V c)), off by at most about Bi / 3"]
    S08["S08 effectiveness from NTU and C_r"] --> S09["S09 U A F dT_lm gives the same heat rate"]
    S10["S10 ideal Rankine cycle"] --> S11["S11 losses in turbine and pump"]
    S12["S12 ideal Brayton cycle"] --> S13["S13 losses and the best pressure ratio"]
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | Through plane layers in series between two fluids, the steady heat flux is $q = (T_i - T_o) / R$ with $R = 1/h_i + \sum_j L_j / k_j + 1/h_o$, and the temperature falls linearly within each layer, by $q L_j / k_j$ across layer $j$ | [1](01-composite-wall.md) | `figures/series.svg` | `src/wall.c#wall_series` | `tests/test_wall.c#test_series_layers` |
| S02 | Through strips of different conductivity side by side, each spanning the thickness $L$ between two isothermal faces with insulated edges, the heat rate is $Q' = (T_h - T_c) \sum_j k_j H_j / L$ and the temperature is the same linear profile in every strip | [1](01-composite-wall.md) | `figures/parallel.svg` | `src/wall.c#wall_2d` | `tests/test_wall.c#test_parallel_strips` |
| S03 | In a wall with a layer of strips between two plain layers, the heat rate lies between the adiabatic-plane network (each strip a series path through the whole wall, the paths in parallel) and the isothermal-plane network (the layers in series, the strips in parallel within their layer); the heat entering the warm face equals the heat leaving the cold face, and the computed rate settles as the grid is refined | [1](01-composite-wall.md) | `figures/bounds.svg` | `src/wall.c#wall_2d` | `tests/test_wall.c#test_series_parallel_bounds`, `tests/test_wall.c#test_rejects_bad_walls` |
| S04 | A straight fin with an insulated tip gives off $Q = \sqrt{hPkA}\,\theta_b \tanh mL$, $m = \sqrt{hP/(kA)}$, the fraction $\tanh(mL)/(mL)$ of a fin as hot as its base | [2](02-fins.md) | `figures/fin-efficiency.svg` | `src/fin.c#fin_solve`, `src/fin.c#fin_efficiency` | `tests/test_fin.c#test_fin_heat_rate`, `tests/test_fin.c#test_fin_refusals` |
| S05 | With a film $h_t$ on the tip and $H = h_t/(km)$, $Q = \sqrt{hPkA}\,\theta_b (\sinh mL + H\cosh mL)/(\cosh mL + H\sinh mL)$ | [2](02-fins.md) | `figures/fin-profile.svg` | `src/fin.c#fin_solve` | `tests/test_fin.c#test_fin_tip`, `tests/test_fin.c#test_fin_convergence` |
| S06 | A slab cooled on both faces follows $\theta/\theta_0 = \sum_n C_n \cos(\zeta_n x/L)\,e^{-\zeta_n^2 Fo}$ with $\zeta_n\tan\zeta_n = Bi$ | [3](03-transient-conduction.md) | `figures/transient-slab.svg` | `src/transient.c#slab_cool`, `src/transient.c#biot_number` | `tests/test_transient.c#test_slab_series`, `tests/test_transient.c#test_slab_energy`, `tests/test_transient.c#test_transient_refusals` |
| S07 | A body that is uniform inside cools as $\theta_0 \exp(-hAt/(\rho Vc))$; a slab differs from that by about $\frac13 Bi\,\theta_0$ at most for a small $Bi$, less than 5 % when $Bi < 0.1$ | [3](03-transient-conduction.md) | `figures/transient-lumped.svg` | `src/transient.c#lumped_cooling` | `tests/test_transient.c#test_lumped_agrees`, `tests/test_transient.c#test_lumped_formula` |
| S08 | $Q = \varepsilon C_\min(T_{h,in} - T_{c,in})$ with $\varepsilon(NTU, C_r)$ in closed form for parallel flow, counterflow and one shell pass with two tube passes | [4](04-heat-exchangers.md) | `figures/hx-effectiveness.svg` | `src/exchanger.c#hx_effectiveness`, `src/exchanger.c#hx_duty_ntu` | `tests/test_exchanger.c#test_hx_streams`, `tests/test_exchanger.c#test_hx_limits`, `tests/test_exchanger.c#test_hx_refusals` |
| S09 | $Q = UA\,F\,\Delta T_{lm}$ with the outlets that belong to $Q$ has the $Q$ of S08 as its solution | [4](04-heat-exchangers.md) | `figures/hx-balance.svg` | `src/exchanger.c#hx_surface_rate`, `src/exchanger.c#hx_duty_lmtd` | `tests/test_exchanger.c#test_hx_methods_agree` |
| S10 | $\eta = 1 - (h_2 - h_3)/(h_1 - h_4)$ with $s_2 = s_1$, $s_4 = s_3$ | [5](05-rankine-cycle.md) | `figures/rankine-ts.svg` | `src/rankine.c#rankine`, `src/steam.c#steam_saturated`, `src/steam.c#steam_saturation_temperature`, `src/steam.c#steam_saturation_pressure`, `src/steam.c#steam_state`, `src/steam.c#steam_at_entropy` | `tests/test_rankine.c#test_rankine_examples`, `tests/test_rankine.c#test_rankine_states`, `tests/test_rankine.c#test_rankine_balance`, `tests/test_rankine.c#test_rankine_refusals` |
| S11 | $h_1 - h_2 = \eta_t(h_1 - h_{2s})$ and $h_4 - h_3 = (h_{4s} - h_3)/\eta_p$ | [5](05-rankine-cycle.md) | `figures/rankine-pressure.svg` | `src/rankine.c#rankine`, `src/steam.c#steam_at_enthalpy` | `tests/test_rankine.c#test_rankine_examples`, `tests/test_rankine.c#test_rankine_losses` |
| S12 | $\eta = 1 - r^{-(\gamma - 1)/\gamma}$ | [6](06-brayton-cycle.md) | `figures/brayton-ideal.svg` | `src/brayton.c#brayton_simulate`, `src/brayton.c#brayton_ideal_efficiency` | `tests/test_brayton.c#test_brayton_ideal`, `tests/test_brayton.c#test_brayton_order`, `tests/test_brayton.c#test_brayton_temperatures`, `tests/test_brayton.c#test_brayton_refusals` |
| S13 | $w/c_p = \eta_t T_3(1 - 1/\rho) - T_1(\rho - 1)/\eta_c$, greatest at $\rho^2 = \eta_c\eta_t T_3/T_1$ | [6](06-brayton-cycle.md) | `figures/brayton-work.svg` | `src/brayton.c#brayton_simulate`, `src/brayton.c#brayton_best_ratio` | `tests/test_brayton.c#test_brayton_losses`, `tests/test_brayton.c#test_brayton_best_ratio` |

## Checks and tolerances

A flux error is $\lvert q - q^\text{net} \rvert / \lvert q^\text{net} \rvert$ against the resistance network; a temperature error is the largest $\lvert T - T^\text{net} \rvert$ over all faces (or cells), divided by the overall temperature difference. Every solve starts from outputs filled with NaN, a value that is not a number counts as a failure, and every comparison needs all its outputs finite.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_series_layers` | three walls (plaster, brick and mineral wool between room air and outside air; copper and steel between two held temperatures; one steel layer between two held temperatures), each with 1, 7 and 50 cells per layer: the flux error and the temperature error at the surfaces and interfaces; all 9 solved | 10⁻¹⁰; 10⁻¹⁰; exact |
| `test_parallel_strips` | a 0.2 m wall, 1 m high, of wooden studs and insulation in four strips, held at 20 °C and 0 °C, on 20 × 50 and 40 × 100 cells: the error of the heat rate entering and leaving against $\Delta T \sum_j k_j H_j / L$ and the temperature error over all cells against the linear profile; both grids solved | 10⁻¹⁰; 10⁻¹⁰; exact |
| `test_series_parallel_bounds` | a 0.3 m wall, 1 m high: concrete, then a layer of a steel stud 0.1 m high and insulation, then concrete, on $3m \times 10m$ cells for $m = 2, 4, 8, 16$: the heat rate against the adiabatic-plane and isothermal-plane networks; heat in against heat out; the change of the heat rate between successive grids; all four grids solved | strictly between; 10⁻¹⁰ relative; strictly shrinking |
| `test_rejects_bad_walls` | `wall_series` with no layer, a zero thickness, a negative conductivity, a negative film coefficient, a NaN fluid temperature and zero cells per layer, and `wall_2d` with a zero-width grid, a zero height and a zero conductivity in one cell, return $-1$ (9 bad calls), while the 9 walls of `test_series_layers` and a uniform 2D wall are solved | exact |
| `test_fin_heat_rate` | an aluminium pin with $mL = 0.1, \dots, 5$ (seven lengths), insulated tip, 50 cells: heat rate and efficiency against the closed forms, cell temperatures over $\theta_b$ against $\cosh m(L - x)/\cosh mL$ | 0.5 %; 0.5 %; 0.005 |
| `test_fin_tip` | the same lengths with $H = 0.05, 0.5, 1, 20$: the heat rate | 0.5 % |
| `test_fin_convergence` | $mL = 2$, $H = 0.5$, 25 to 1600 cells: the order at which the error of the heat rate falls | 1.9 to 2.1 |
| `test_fin_refusals` | no cells, a base temperature that is not a number, a zero length, a negative film are refused; without a film no heat and no efficiency | exact |
| `test_slab_series` | a 20 mm steel slab on 100 cells, $Bi = 0.01, 0.1, 1, 3, 10$, $Fo = 0.1, 0.2, 0.5, 1, 2$: every cell against 40 terms of the series | $10^{-3}\,\theta_0$ |
| `test_slab_energy` | $Bi = 1$, 200 steps: the heat through the film against the heat lost | 10⁻¹⁰ |
| `test_lumped_agrees` | $Bi = 0.1, 0.05, 0.02, 0.01$ until $Bi\,Fo = 4$: the largest difference between the lumped model and any cell; for $Bi = 0.01$ over $Bi$ against $\frac13$ | $\frac12 Bi$; 10 % |
| `test_lumped_formula` | a 10 mm steel ball: the time constant 312 s, $1/e$ after it and one half after $\ln 2$ of it | 10⁻¹² |
| `test_transient_refusals` | bad slabs, cells, steps, times and bodies | exact |
| `test_hx_methods_agree` | 216 exchangers (three arrangements, $NTU$ 0.1 to 5, $C_r$ 0.05 to 1, either stream with $C_\min$): the heat rate by $\varepsilon$-NTU against that by the log mean temperature difference | 10⁻⁹ |
| `test_hx_streams` | parallel flow and counterflow, 72 exchangers: both streams integrated in 2000 Runge–Kutta steps against the outlets, over the inlet difference | 10⁻⁹ |
| `test_hx_limits` | $C_r = 0$, $C_r = 1$, $NTU = 100$ against their limits; $C_r = 1 - 10^{-9}$ against $C_r = 1$; the order of the three arrangements | 10⁻¹²; 10⁻⁸; exact |
| `test_hx_refusals` | negative $NTU$, $C_r > 1$, unknown arrangements, bad streams, heat rates out of range; equal inlets give no heat | exact |
| `test_steam_printed_states`, `test_steam_boiling_line` | $v$, $h$, $s$ at six states and six points of the boiling line against the nine digits printed in IAPWS R7-97(2012) | 5 × 10⁻⁹ |
| `test_steam_consistent` | 41 pressures from 1 kPa to 16 MPa: equal $h - Ts$ of boiling liquid and dry vapour, over the heat of evaporation; states found again from $s$ and $h$ | 5 × 10⁻⁴; 10⁻¹⁰ |
| `test_steam_refusals` | temperatures and pressures outside the regions, unreachable entropies and enthalpies | exact |
| `test_rankine_examples` | six worked examples of Çengel and Boles and of Moran and Shapiro: thermal efficiency against the printed three digits | 0.001 (absolute) |
| `test_rankine_states` | the four enthalpies and the inlet entropy of one of them | 1 kJ/kg; 0.002 kJ/(kg K) |
| `test_rankine_balance` | heat in − heat out against the net work; entropy constant or rising; less than Carnot's efficiency | 10⁻¹²; exact |
| `test_rankine_losses` | work of the turbine × 0.85 and of the pump / 0.85 | 10⁻¹⁰ |
| `test_rankine_refusals` | reversed pressures, wet inlet, bad efficiencies, pressures out of range | exact |
| `test_brayton_ideal` | 18 ideal cycles ($\gamma$ 1.3, 1.4, 5/3; ratios 1.5 to 40) simulated in 4000 steps: efficiency against $1 - r^{-(\gamma - 1)/\gamma}$ | 10⁻⁸ |
| `test_brayton_order` | order of the error for 100 and 200 steps against 4 | 0.05 (relative) |
| `test_brayton_temperatures` | other temperatures and $c_p$: the same efficiency; heat in − heat out against the net work | 10⁻¹² |
| `test_brayton_losses` | the 18 cycles with $\eta_c = 0.80$, $\eta_t = 0.85$: net work over the heat supplied, and efficiency, against the closed forms; below the ideal efficiency | 10⁻⁸; exact |
| `test_brayton_best_ratio` | the ratio with the most work among 401 simulated ones, with and without losses | 0.0015 |
| `test_brayton_refusals` | bad steps, gases, ratios and efficiencies; a compressor that alone reaches the turbine inlet temperature; no ratio with net work | exact |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
