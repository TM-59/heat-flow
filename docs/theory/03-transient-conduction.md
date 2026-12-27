# 3. Transient conduction and the lumped capacitance model

A hot part lowered into a cooler fluid loses heat through its surface, and the inside follows with a delay. When conduction inside is much faster than the film outside, the part has one temperature and cools as a single exponential; the Biot number says when that is allowed. The model computes the cooling of a slab in full and measures how far the lumped model is from it. Every measured number quoted here is taken from the output of `make test` or from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S06 — Cooling of a slab

**Statement.** A slab of the thickness $2L$, everywhere $\theta_0$ above the fluid at $t = 0$ and cooled on both faces with the film coefficient $h$, has with $x$ measured from the middle

$$\frac{\theta(x, t)}{\theta_0} = \sum_{n \ge 1} \frac{4\sin\zeta_n}{2\zeta_n + \sin 2\zeta_n} \cos\frac{\zeta_n x}{L}\; e^{-\zeta_n^2 Fo}, \qquad \zeta_n \tan\zeta_n = Bi,$$

$$Bi = \frac{hL}{k}, \qquad Fo = \frac{k t}{\rho c L^2}.$$

![Temperature in a cooling slab](figures/transient-slab.svg)

*Figure: the temperature from the middle to the face for $Bi = 1$ from `slab_cool` on 100 cells (dots, every fifth cell) and from the series (lines).*

**Assumptions and where they break.** Constant properties and film coefficient, no radiation, faces much larger than the thickness, the fluid stays at its temperature. At the first instant the series needs endlessly many terms and the grid cannot resolve the thin cooled layer; the check starts at $Fo = 0.1$.

**Derivation outline.** Separating $\rho c\,\partial_t\theta = k\,\partial_x^2\theta$ gives $\cos(\zeta x / L)\,e^{-\zeta^2 Fo}$, symmetric about the middle; the film condition $-k\,\partial_x\theta = h\theta$ at $x = L$ selects the $\zeta_n$, and the coefficients expand the constant $\theta_0$ in these functions. See Incropera, DeWitt, Bergman and Lavine, *Fundamentals of Heat and Mass Transfer*, section 5.5, and Carslaw and Jaeger, *Conduction of Heat in Solids*, section 3.11.

**Code.** `slab_cool` in `src/transient.c`: finite volumes on half the slab, the mean of the heat flows at the old and the new time (Crank–Nicolson), a tridiagonal system in every step; `biot_number` returns $Bi$.

**Check.** `test_slab_series`: a steel slab of 20 mm with $Bi$ = 0.01, 0.1, 1, 3, 10 on 100 cells in steps of $2.5 \times 10^{-4}$ of $Fo$: every cell at $Fo$ = 0.1, 0.2, 0.5, 1, 2 is the series (40 terms) within $1 \times 10^{-3}\,\theta_0$. `test_slab_energy`: the heat through the film is the heat the slab loses, to $1 \times 10^{-10}$. `test_transient_refusals`: bad slabs, steps and bodies are refused. Measured: within $3.1 \times 10^{-5}\,\theta_0$; heat balance within $2.2 \times 10^{-13}$.

## S07 — The lumped model, and when it holds

**Statement.** A body of the volume $V$ and the surface $A$ that is uniform inside cools as

$$\theta(t) = \theta_0 \exp\!\left(-\frac{hAt}{\rho V c}\right).$$

For a slab $hAt / (\rho V c) = Bi\,Fo$, and the lumped temperature differs from that of any point of the slab by at most about $\tfrac13 Bi\,\theta_0$ for a small $Bi$, so by less than $\tfrac12 Bi\,\theta_0$: under 5 % of $\theta_0$ when $Bi < 0.1$.

![Lumped model and slab for two Biot numbers](figures/transient-lumped.svg)

*Figure: the middle and the face of the slab from `slab_cool` and the exponential of `lumped_cooling` against $Bi\,Fo$ for $Bi = 0.1$ and $Bi = 1$.*

**Assumptions and where they break.** The temperature differences inside are small against that across the film, which is what $Bi \ll 1$ says; for other shapes $L$ is $V/A$ or the half thickness, with somewhat different limits. The lumped model is never exact at the face in the first moments: the face cools at once by about $\tfrac13 Bi\,\theta_0$ more than the mean.

**Derivation outline.** The balance $\rho V c\,\dot\theta = -hA\theta$ gives the exponential. For a small $Bi$ the slab has after $Fo \approx 1$ the profile $1 - \tfrac12 Bi\,x^2/L^2$ about its mean, which puts the face $\tfrac13 Bi$ below the mean and the middle $\tfrac16 Bi$ above; with $\zeta_1^2 \approx Bi(1 - \tfrac13 Bi)$ the difference from the exponential at $\tau = Bi\,Fo$ is $\tfrac13 Bi(\tau - 1)e^{-\tau}$ at the face and $Bi(\tfrac13\tau + \tfrac16)e^{-\tau}$ in the middle. The first is largest, $\tfrac13 Bi$, as $\tau \to 0$; the second reaches only $0.202\,Bi$. See Incropera et al., sections 5.1 and 5.2.

**Code.** `lumped_cooling` in `src/transient.c`.

**Check.** `test_lumped_agrees`: for $Bi$ = 0.1, 0.05, 0.02, 0.01, over all cells and all times until $Bi\,Fo = 4$, the largest difference is at most $\tfrac12 Bi$, and for $Bi = 0.01$ it is $\tfrac13 Bi$ within 10 % (the outermost cell centre lies half a cell inside the face). `test_lumped_formula`: a steel ball of 10 mm has the time constant $\rho c d / (6h) = 312$ s and has lost half its excess after $\ln 2$ of it. Measured: largest differences 0.0294, 0.0154, 0.0064 and 0.0032 of $\theta_0$, that is 0.294, 0.309, 0.319 and 0.323 times $Bi$.
