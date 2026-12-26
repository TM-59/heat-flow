# 1. Steady conduction through composite walls

How much heat a wall lets through, and how cold its inner surface gets, decide the heating bill of a building, whether moisture condenses on the wall, and how thick the insulation of a furnace or a cold store has to be. In steady state, with no heat generated inside, Fourier's law $q = -k\, \partial T / \partial x$ and the conservation of energy reduce a plane wall to a chain of thermal resistances, exactly like resistors carrying a current: in series through layers, in parallel through strips side by side. The model solves the conduction equation by the finite-volume method, in one dimension for layers and in two for strips, and compares the result with the resistance networks. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — Layers in series: q = ΔT / (1/hᵢ + Σ L/k + 1/hₒ)

**Statement.** A plane wall of layers $j = 1, \dots, n$ with thicknesses $L_j$ and conductivities $k_j$ separates a fluid at $T_i$ (film coefficient $h_i$) from a fluid at $T_o$ (film coefficient $h_o$). In steady state the heat flux is the same through every layer and every film,

$$q = \frac{T_i - T_o}{R}, \qquad R = \frac{1}{h_i} + \sum_{j=1}^{n} \frac{L_j}{k_j} + \frac{1}{h_o},$$

the temperature is linear within each layer, and the surface and interface temperatures follow by subtracting $q$ times the resistances passed: $T_{s,i} = T_i - q / h_i$, then $T$ falls by $q L_j / k_j$ across layer $j$. A surface held at a given temperature is the limit $h \to \infty$.

For the test wall of 15 mm plaster ($k = 0.7$), 200 mm brick ($k = 0.72$) and 100 mm mineral wool ($k = 0.04$) between room air at 20 °C ($h_i = 8$) and outside air at −5 °C ($h_o = 25$): $R = 2.964206$ m² K/W, $q = 8.433961$ W/m², and the inner surface is at 18.945755 °C.

![Temperature through a three-layer wall](figures/series.svg)

*Figure: the temperature through the test wall from the resistance network (line, with the air temperatures at both ends beyond the films) and the surface and interface temperatures of `wall_series` with 7 cells per layer (dots).*

**Assumptions and where they break.** Steady state; no heat generated inside the wall; each layer homogeneous and isotropic with a conductivity that does not depend on temperature; perfect contact between layers (a contact resistance would add one more term to $R$); the wall infinite in its plane, so heat flows only through it. The films lump convection, and radiation linearised around the surface temperature, into one constant $h$; real film coefficients depend on the wind, on the temperature difference and on the orientation of the surface. Real walls have mortar joints, studs and fixings that conduct across the insulation: S02 and S03.

**Derivation outline.** With no generation, $\mathrm{d}q / \mathrm{d}x = 0$, so $q$ is constant; within a layer Fourier's law $q = -k\, \mathrm{d}T / \mathrm{d}x$ with constant $k$ makes $T$ linear with a drop of $q L_j / k_j$; at the surfaces Newton's law of cooling gives drops of $q / h$. Adding the drops from $T_i$ to $T_o$ gives $T_i - T_o = q R$. See Incropera, DeWitt, Bergman and Lavine, *Fundamentals of Heat and Mass Transfer*, section 3.1, and Çengel and Ghajar, *Heat and Mass Transfer*, chapter 3.

**Code.** `wall_series` in `src/wall.c` divides each layer into equal cells, writes the energy balance of every cell with the face conductance $1 / (\Delta x_P / (2 k_P) + \Delta x_E / (2 k_E))$ between neighbours (the harmonic mean, which is exact for a piecewise-constant $k$) and $1 / (1/h + \Delta x / (2k))$ to each fluid, solves the tridiagonal system by the Thomas algorithm, and returns the flux and the temperatures at the two surfaces and the interfaces.

**Check.** `test_series_layers`: for the test wall, a wall of 5 mm copper ($k = 400$) and 10 mm steel ($k = 16$) held at 100 °C and 20 °C, and a single 10 mm steel layer held at 100 °C and 20 °C, each with 1, 7 and 50 cells per layer, the flux agrees with $(T_i - T_o) / R$ to 10⁻¹⁰ relative and every surface and interface temperature with the network to 10⁻¹⁰ of $T_i - T_o$; all 9 walls are solved. Measured: largest flux error $1.8 \times 10^{-12}$ (copper and steel, 50 cells per layer) and largest temperature error $1.8 \times 10^{-14}$ of $T_i - T_o$; for the test wall $q = 8.433960749$ W/m² against the network's 8.433960749 W/m², with the inner surface at 18.945755 °C, the interfaces at 18.765027 and 16.422260 °C and the outer surface at −4.662642 °C.

## S02 — Strips in parallel: Q' = ΔT Σ kⱼ Hⱼ / L

**Statement.** A wall of thickness $L$ and height $H$ is made of strips $j$ of heights $H_j$ ($\sum_j H_j = H$) and conductivities $k_j$, stacked along $y$, each spanning the whole thickness. With the faces $x = 0$ and $x = L$ held at $T_h$ and $T_c$ and the top and bottom insulated, the temperature is

$$T(x, y) = T_h - (T_h - T_c)\, \frac{x}{L} \quad \text{in every strip}, \qquad Q' = (T_h - T_c) \sum_j \frac{k_j H_j}{L},$$

so the strips are thermal resistances $L / (k_j H_j)$ in parallel and no heat crosses from one strip to another.

For the test wall of 0.2 m thickness and 1 m height, with wooden studs ($k = 0.13$) at $0 \le y < 0.1$ and $0.6 \le y < 0.7$ m and insulation ($k = 0.04$) elsewhere, held at 20 °C and 0 °C: $Q' = 100 \times (0.13 \times 0.2 + 0.04 \times 0.8) = 5.8$ W/m.

![Heat flux through studs and insulation side by side](figures/parallel.svg)

*Figure: the heat flux $q_x$ through the warm face against the height $y$ for the test wall, from $k_j (T_h - T_c) / L$ (line) and from `wall_2d` on 20 × 50 cells (dots).*

**Assumptions and where they break.** Those of S01, and the strips really span the whole thickness between two isothermal faces. Then the one-dimensional profile already satisfies the conduction equation, the boundary conditions and the continuity of temperature and normal flux at every strip boundary, so it is the solution. As soon as one face is not isothermal (a surface film) or a strip stops part way through the wall, heat spreads sideways and the parallel formula becomes an approximation: S03.

**Derivation outline.** The proposed $T$ is linear in $x$ and independent of $y$, so $\nabla \cdot (k \nabla T) = 0$ within each strip; at a strip boundary the temperatures agree and the normal flux $-k\, \partial T / \partial y$ is zero on both sides, so the interface conditions hold; the faces and the insulated edges are satisfied. The steady conduction problem has a unique solution, so this is it. Each strip carries $k_j H_j (T_h - T_c) / L$. See Incropera et al., section 3.1.3, on composite walls.

**Code.** `wall_2d` in `src/wall.c` divides the wall into $n_x \times n_y$ equal cells with a conductivity each, writes the energy balance of every cell with harmonic-mean face conductances in $x$ and $y$, conductance $2 k_P \Delta y / \Delta x$ to a held face and none through an insulated edge, solves the banded system by Gaussian elimination, and returns the cell temperatures and the heat rates through the warm and the cold face.

**Check.** `test_parallel_strips`: on 20 × 50 and 40 × 100 cells, the heat rates through both faces agree with $\Delta T \sum_j k_j H_j / L$ to 10⁻¹⁰ relative, and every cell temperature with the linear profile at its centre to 10⁻¹⁰ of $\Delta T$; both grids are solved. Measured: heat rates within $1.4 \times 10^{-13}$ of 5.8 W/m and cell temperatures within $3.7 \times 10^{-14}$ of $\Delta T$; the row fluxes of the figure are within $7.8 \times 10^{-14}$ of $k_j \Delta T / L$.

## S03 — A series–parallel wall: between two networks, and heat in equals heat out

**Statement.** Put a layer of strips between two plain layers: thicknesses $L_1, L_2, L_3$, the middle one made of strips $j$ with heights $H_j$ and conductivities $k_{2j}$, held at $T_h$ and $T_c$ with insulated edges. Two networks bound the heat rate:

$$Q'_\text{a} = \Delta T \sum_j \frac{H_j}{L_1 / k_1 + L_2 / k_{2j} + L_3 / k_3} \;\le\; Q' \;\le\; Q'_\text{i} = \frac{\Delta T}{\dfrac{L_1}{k_1 H} + \dfrac{L_2}{\sum_j k_{2j} H_j} + \dfrac{L_3}{k_3 H}}.$$

$Q'_\text{a}$ treats the planes of constant $y$ at the strip boundaries as adiabatic (each strip a series path through the whole wall, the paths in parallel); $Q'_\text{i}$ treats the planes of constant $x$ at the layer interfaces as isothermal (the layers in series, the strips in parallel inside theirs). In the steady state the heat entering the warm face equals the heat leaving the cold face.

For the test wall, concrete ($k = 1$, 0.1 m), then a steel stud ($k = 50$, 0.1 m high) beside insulation ($k = 0.04$, 0.9 m high) 0.1 m thick, then concrete again (0.1 m), $H = 1$ m, held at 20 °C and 0 °C: $Q'_\text{a} = 16.567657$ W/m and $Q'_\text{i} = 90.968208$ W/m. The stud is a thermal bridge: it carries far more than its share, and the concrete spreads heat towards it and away from it.

![Heat rate of a wall with a steel stud against the grid](figures/bounds.svg)

*Figure: the heat rate of the test wall from `wall_2d` on $3m \times 10m$ cells against $m = 2, 4, 8, 16, 32$ (dots), with the adiabatic-plane and the isothermal-plane networks as horizontal lines.*

**Assumptions and where they break.** Those of S01. The bounds hold for the exact solution of the continuous problem; the computed rate approaches it as the grid is refined, with an error that is small against the gap between the bounds on the grids checked (the gap here is a factor of 5.5). Near the corners of the stud the temperature gradient is singular, which slows the convergence; the check therefore asks only that the change between successive grids shrinks, not for a particular order.

**Derivation outline.** Two variational principles bound the conductance $Q' / \Delta T$ of the wall. Dirichlet's principle: the steady temperature field minimises the dissipation $\int k \lvert \nabla T \rvert^2$ among fields with the given face temperatures, and the minimum is $Q' \Delta T$; forcing the layer interfaces to be isothermal restricts the fields allowed, so the minimum can only rise, and the restricted problem is the layers in series with the strips in parallel inside theirs: $Q' \le Q'_\text{i}$. Thomson's principle: the steady heat flux minimises $\int \lvert \mathbf{q} \rvert^2 / k$ among divergence-free fluxes carrying a given total heat, and the minimum is that heat squared over the conductance; forcing the strip boundaries to be adiabatic restricts the fluxes allowed, so the resistance can only rise, and the restricted problem is the strips of S01 in parallel: $Q'_\text{a} \le Q'$. These are the classical bounds on a composite wall; see Incropera et al., section 3.1.3, and the "isothermal and adiabatic planes" methods of ASHRAE, *Handbook — Fundamentals*, chapter on thermal transmittance. Heat in equals heat out because the cell balances add up to the balance of the whole wall: every interior face appears in two cells with opposite signs.

**Code.** `wall_2d` in `src/wall.c`, as in S02; it returns $-1$ for a grid with fewer than one cell in either direction, a non-positive thickness or height, a conductivity that is not a positive finite number in any cell or a temperature that is not finite. `wall_series` returns $-1$ for no layer, a thickness or conductivity that is not a positive finite number, a negative or NaN film coefficient, a temperature that is not finite or fewer than one cell per layer.

**Check.** `test_series_parallel_bounds`: on $3m \times 10m$ cells for $m = 2, 4, 8, 16$, the heat rate lies strictly between $Q'_\text{a}$ and $Q'_\text{i}$, the heat through the warm face equals the heat through the cold face to 10⁻¹⁰ relative, and the change of the heat rate from one grid to the next shrinks with every refinement; all four grids are solved. Measured: 19.015528, 19.700465, 20.063103 and 20.246319 W/m for $m = 2, 4, 8, 16$ (and 20.337100 W/m for $m = 32$ in the figure), between 16.567657 and 90.968208 W/m; the changes 0.685, 0.363 and 0.183 W/m halve with each refinement, a first-order approach set by the corners of the stud; heat in equals heat out within $8.3 \times 10^{-13}$. On the finest grid checked the wall carries 22 % more than the adiabatic-plane network, which ignores the spreading of heat in the concrete towards the stud, and less than a quarter of the isothermal-plane network. 9 of 9 bad calls are refused and 10 of 10 good walls solved. `test_rejects_bad_walls`: the nine bad calls are refused while the nine walls of `test_series_layers` and a uniform 2D wall are solved.
