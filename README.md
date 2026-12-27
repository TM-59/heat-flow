# heat-flow

Thermal-fluid engineering in C11: conduction, fins, heat exchangers, power cycles and pipe flow, each checked against theory.

Plain C11 with only `libm`. Every law, formula or theorem the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with a figure, the function that implements it and the test that checks it numerically.

## Models

### Steady conduction through composite walls

In steady state a plane wall is a network of thermal resistances: $L / k$ for each layer and $1 / h$ for each surface film, in series through layers and in parallel through strips side by side. `wall_series` solves one-dimensional conduction through layers between two fluids, and `wall_2d` two-dimensional conduction through a wall whose cells each have their own conductivity, both by the finite-volume method with harmonic-mean face conductances; the tests compare them with the resistance networks, and show where the networks stop being exact ([src/wall.c](src/wall.c), theory in [docs/theory/01-composite-wall.md](docs/theory/01-composite-wall.md)).

![Temperature through a three-layer wall](docs/theory/figures/series.svg)

![Heat rate of a wall with a steel stud against the grid](docs/theory/figures/bounds.svg)

What `make test` compares with theory (measured on the current code):

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| Plaster, brick and mineral wool between air at 20 °C and −5 °C: heat flux | 8.433960749 W/m² (relative error at most $3.5 \times 10^{-13}$ on 1, 7 and 50 cells per layer) | $\Delta T / (1/h_i + \sum L/k + 1/h_o) = 8.433960749$ W/m² | 10⁻¹⁰ |
| Three series walls, 1, 7 and 50 cells per layer: flux and surface and interface temperatures | flux within $1.8 \times 10^{-12}$, temperatures within $1.8 \times 10^{-14}$ of $\Delta T$ | the series network | 10⁻¹⁰ |
| Wooden studs beside insulation, 20 × 50 and 40 × 100 cells: heat rate | 5.8 W/m within $1.4 \times 10^{-13}$ | $\Delta T \sum_j k_j H_j / L = 5.8$ W/m | 10⁻¹⁰ |
| The same wall: temperature in every cell | within $3.7 \times 10^{-14}$ of $\Delta T$ | the same linear profile in every strip | 10⁻¹⁰ |
| Steel stud between concrete layers, 4 grids: heat rate | 19.02 to 20.25 W/m | between 16.57 W/m (adiabatic planes) and 90.97 W/m (isothermal planes) | strictly between |
| The same wall: heat in against heat out; change between grids | within $8.3 \times 10^{-13}$; 0.685, 0.363, 0.183 W/m | equal; shrinking | 10⁻¹⁰; strictly shrinking |
| Bad walls | 9 of 9 refused, 10 of 10 good walls solved | refused | exact |

### Fins

`fin_solve` computes the temperature along a straight fin and the heat it takes from its base by the finite-volume method, and `fin_efficiency` compares that with a fin as hot as its base everywhere ([src/fin.c](src/fin.c), theory in [docs/theory/02-fins.md](docs/theory/02-fins.md)).

![Efficiency of a straight fin against mL](docs/theory/figures/fin-efficiency.svg)

| Check | Measured | Tolerance |
|---|---|---|
| Heat rate and efficiency $\tanh(mL)/(mL)$, $mL = 0.1$ to 5, 50 cells | within 0.125 % | 0.5 % |
| Heat rate with a tip that gives off heat, 28 fins, 50 cells | within 0.125 % | 0.5 % |
| Order of the error from 25 to 1600 cells | 1.9987 to 2.0000 | 1.9 to 2.1 |

### Transient conduction and the lumped capacitance model

`slab_cool` follows the temperature inside a cooling slab, and `lumped_cooling` gives the single exponential that replaces it when the Biot number is small ([src/transient.c](src/transient.c), theory in [docs/theory/03-transient-conduction.md](docs/theory/03-transient-conduction.md)).

![The lumped model against the middle and the face of a slab](docs/theory/figures/transient-lumped.svg)

| Check | Measured | Tolerance |
|---|---|---|
| Slab against the exact series, $Bi$ = 0.01 to 10 | within $3.1 \times 10^{-5}$ of the initial excess | $1 \times 10^{-3}$ |
| Lumped model against any point of the slab, $Bi = 0.1$ | at most 2.9 % of the initial excess | 5 % |
| The same for $Bi = 0.05, 0.02, 0.01$ | at most 1.5 %, 0.64 %, 0.32 % | $\frac12 Bi$ |

### Heat exchangers

`hx_duty_ntu` takes the heat rate from the effectiveness, `hx_duty_lmtd` solves for it with the log mean temperature difference, for parallel flow, counterflow and one shell pass with two tube passes ([src/exchanger.c](src/exchanger.c), theory in [docs/theory/04-heat-exchangers.md](docs/theory/04-heat-exchangers.md)).

![Effectiveness of three arrangements](docs/theory/figures/hx-effectiveness.svg)

| Check | Measured | Tolerance |
|---|---|---|
| Heat rate of 216 exchangers by both methods | equal within $4.5 \times 10^{-16}$ (relative) | $1 \times 10^{-9}$ |
| Streams integrated along the exchanger, 72 cases | outlets within $8.3 \times 10^{-14}$ of the inlet difference | $1 \times 10^{-9}$ |

### Rankine cycle

`rankine` computes the works, the heats and the efficiency of a steam plant from the two pressures, the inlet temperature and the efficiencies of turbine and pump ([src/rankine.c](src/rankine.c), theory in [docs/theory/05-rankine-cycle.md](docs/theory/05-rankine-cycle.md)). The steam table is built in: IAPWS-IF97 for liquid, vapour and the boiling line ([src/steam.c](src/steam.c)).

![An ideal Rankine cycle in the T-s diagram](docs/theory/figures/rankine-ts.svg)

| Worked example | Model | Printed |
|---|---|---|
| Çengel and Boles 10-1: 3 MPa, 350 °C, 75 kPa | 0.2602 | 0.260 |
| Çengel and Boles 10-3: 3 MPa, 350 °C, 10 kPa | 0.3344 | 0.334 |
| 3 MPa, 600 °C, 10 kPa | 0.3726 | 0.373 |
| 15 MPa, 600 °C, 10 kPa | 0.4303 | 0.430 |
| Moran and Shapiro 8.1: 8 MPa saturated, 8 kPa | 0.3708 | 0.371 |
| Moran and Shapiro 8.2: the same, turbine and pump 85 % | 0.3144 | 0.314 |

The tolerance is 0.001. The steam table reproduces the check values of the release within $2.9 \times 10^{-9}$ (tolerance $5 \times 10^{-9}$).

### Brayton cycle

`brayton_simulate` follows a gas through compressor, heater and turbine in steps of the pressure, with losses in both machines ([src/brayton.c](src/brayton.c), theory in [docs/theory/06-brayton-cycle.md](docs/theory/06-brayton-cycle.md)).

![Efficiency of the ideal cycle for three gases](docs/theory/figures/brayton-ideal.svg)

| Check | Measured | Tolerance |
|---|---|---|
| Ideal efficiency, 18 cycles against $1 - r^{-(\gamma - 1)/\gamma}$ | within $3.3 \times 10^{-12}$ | $1 \times 10^{-8}$ |
| Net work and efficiency with losses, 18 cycles against the closed forms | within $1.8 \times 10^{-10}$ of the heat | $1 \times 10^{-8}$ |
| Order of the integration | 4.005 | 4 ± 0.2 |

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (under a second)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Thermal and fluid engineering: Pipe friction and the Moody chart, Pipe networks by the Hardy Cross method, Radiation between surfaces.

## License

MIT, see [LICENSE](LICENSE).
