# Measured values

Written by `make theory-figs` (tests/theory_figs.c); do not edit by hand.

| Figure | Point | Value |
|---|---|---|
| series.svg | plaster 15 mm, brick 200 mm, mineral wool 100 mm; 20 C (h = 8) to -5 C (h = 25); 7 cells per layer | q = 8.433960749 W/m^2 (network 8.433960749 W/m^2, R = 2.964206 m^2 K/W); surfaces and interfaces 18.945755, 18.765027, 16.422260, -4.662642 C, largest difference 6.8e-15 of dT |
| parallel.svg | stud wall 0.2 m x 1 m, 20 x 50 cells, 20 C to 0 C | Q' = 5.800000000000 W/m through the warm face and 5.800000000000 W/m through the cold face (network 5.8 W/m); row fluxes within 7.8e-14 of k_j dT / L |
| bounds.svg | thermal bridge 0.3 m x 1 m, 3m x 10m cells | Q' = 19.015528, 19.700465, 20.063103, 20.246319, 20.337100 W/m for m = 2, 4, 8, 16, 32; adiabatic-plane network 16.567657 W/m, isothermal-plane network 90.968208 W/m; heat in against heat out within 6.7e-12 |
| fin-efficiency.svg | m L = 1 (L = 0.0791 m), 50 cells | efficiency 0.761549, tanh(mL)/(mL) = 0.761594 |
| fin-efficiency.svg | m L = 3 (L = 0.2372 m), 50 cells | efficiency 0.331534, tanh(mL)/(mL) = 0.331685 |
| fin-efficiency.svg | m L = 5 (L = 0.3953 m), 50 cells | efficiency 0.199732, tanh(mL)/(mL) = 0.199982 |
| fin-profile.svg | m L = 1, H = 0, 50 cells | heat rate 0.761549 of sqrt(h P k A) theta_b |
| fin-profile.svg | m L = 1, H = 1, 50 cells | heat rate 0.999957 of sqrt(h P k A) theta_b |
| fin-profile.svg | m L = 1, H = 20, 50 cells | heat rate 1.279011 of sqrt(h P k A) theta_b |
