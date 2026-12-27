# 2. Heat transfer from fins

Air carries heat away from a surface far less well than the metal below brings it there, so the surface is enlarged with fins. A fin is colder at its tip than at its base, and the longer it is, the less its outer part contributes; the efficiency says how much is lost. The model solves the conduction along a straight fin by the finite-volume method and compares the heat rate with the closed forms. Every measured number quoted here is taken from the output of `make test` or from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S04 — A fin with an insulated tip: efficiency tanh(mL) / (mL)

**Statement.** A straight fin of the length $L$, the constant cross-section $A$ and the perimeter $P$, with its base held $\theta_b$ above the fluid, has the temperature and the heat rate

$$\frac{\theta(x)}{\theta_b} = \frac{\cosh m(L - x)}{\cosh mL}, \qquad Q = \sqrt{hPkA}\;\theta_b \tanh mL, \qquad m = \sqrt{\frac{hP}{kA}}.$$

Over the heat rate $hPL\theta_b$ of a fin as hot as its base everywhere, that is the efficiency

$$\eta = \frac{\tanh mL}{mL}.$$

![Fin efficiency against mL](figures/fin-efficiency.svg)

*Figure: the efficiency from `fin_efficiency` on 50 cells (dots) and $\tanh(mL)/(mL)$ (line).*

**Assumptions and where they break.** Steady state; constant $k$ and $h$; the temperature is uniform over the cross-section, which needs $hA/(Pk) \ll 1$ (a Biot number, see page 3); no radiation. Real film coefficients vary along the fin and fall when fins stand close together.

**Derivation outline.** The heat balance of a slice is $kA\theta'' = hP\theta$, so $\theta = C_1 \cosh m(L - x) + C_2 \sinh m(L - x)$; the insulated tip makes $C_2 = 0$ and the base fixes $C_1$; $Q = -kA\theta'(0)$. See Incropera, DeWitt, Bergman and Lavine, *Fundamentals of Heat and Mass Transfer*, section 3.6.

**Code.** `fin_solve` in `src/fin.c` balances the heat of every cell (conductance $kA/\Delta x$ between centres, half a cell to the base, $hP\Delta x$ to the fluid) and solves the tridiagonal system; `fin_efficiency` divides by the ideal heat rate.

**Check.** `test_fin_heat_rate`: an aluminium pin of 5 mm diameter ($k = 200$, $h = 40$) with $mL = 0.1, 0.3, 0.7, 1, 2, 3, 5$ on 50 cells: heat rate and efficiency are the closed forms within 0.5 %, and every cell temperature within 0.5 % of $\theta_b$. `test_fin_refusals`: bad fins are refused; a fin without a film gives off nothing and has no efficiency. Measured: heat rate and efficiency within 0.125 %, temperatures within 0.12 % of $\theta_b$.

## S05 — A tip that gives off heat

**Statement.** With the film coefficient $h_t$ on the tip and $H = h_t / (km)$,

$$Q = \sqrt{hPkA}\;\theta_b\, \frac{\sinh mL + H\cosh mL}{\cosh mL + H \sinh mL}.$$

For $H < 1$ the tip adds heat, for $H = 1$ the fin acts as if it were endless ($Q = \sqrt{hPkA}\,\theta_b$ at any length).

![Temperature along a fin with an insulated and an open tip](figures/fin-profile.svg)

*Figure: the temperature along the pin with $mL = 1$ from `fin_solve` on 50 cells for $H = 0$, 1 and 20.*

**Assumptions and where they break.** Those of S04. For the usual pin in air $h_t = h$ gives $H = \sqrt{hA/(Pk)} \ll 1$, and the tip hardly matters; it is commonly replaced by an insulated tip on a fin longer by $A/P$.

**Derivation outline.** The solution of S04 with $-k\theta'(L) = h_t\theta(L)$ instead of $\theta'(L) = 0$. Reference as in S04 (table 3.4, case A).

**Code.** `fin_solve` in `src/fin.c`; the tip is joined to the fluid by half a cell in series with $h_t A$.

**Check.** `test_fin_tip`: the seven lengths of S04 with $H = 0.05, 0.5, 1, 20$ on 50 cells: the heat rate is the closed form within 0.5 %. `test_fin_convergence`: for $mL = 2$, $H = 0.5$, from 25 to 1600 cells the error falls with an order between 1.9 and 2.1 at every halving. Measured: within 0.125 %; order 1.9987 to 2.0000.
