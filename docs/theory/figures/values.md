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
| transient-slab.svg | Bi = 1, Fo = 0.1 (0.749 s) | innermost cell 0.993101, outermost cell 0.727188 of theta_0 (series 0.993105, 0.727182) |
| transient-slab.svg | Bi = 1, Fo = 0.3 (2.246 s) | innermost cell 0.891787, outermost cell 0.591792 of theta_0 (series 0.891788, 0.591789) |
| transient-slab.svg | Bi = 1, Fo = 0.8 (5.990 s) | innermost cell 0.619024, outermost cell 0.405758 of theta_0 (series 0.619021, 0.405755) |
| transient-slab.svg | Bi = 1, Fo = 2.0 (14.976 s) | innermost cell 0.254669, outermost cell 0.166922 of theta_0 (series 0.254666, 0.166919) |
| transient-lumped.svg | Bi = 0.1, every 0.01 of Bi Fo | largest difference from the lumped model 0.0294 of theta_0 |
| transient-lumped.svg | Bi = 1.0, every 0.01 of Bi Fo | largest difference from the lumped model 0.1798 of theta_0 |
| hx-effectiveness.svg | parallel flow, C_r = 1 | effectiveness 0.490842 at NTU = 2, 0.499997 at NTU = 6 |
| hx-effectiveness.svg | counterflow, C_r = 1 | effectiveness 0.666667 at NTU = 2, 0.857143 at NTU = 6 |
| hx-effectiveness.svg | one shell pass, two tube passes, C_r = 1 | effectiveness 0.556810 at NTU = 2, 0.585686 at NTU = 6 |
| hx-balance.svg | parallel flow, C = 800 and 1600 W/K, U A = 1600 W/K, 90 and 15 C | 38.008517265 kW by NTU, 38.008517265 kW by LMTD |
| hx-balance.svg | counterflow, C = 800 and 1600 W/K, U A = 1600 W/K, 90 and 15 C | 46.476019586 kW by NTU, 46.476019586 kW by LMTD |
| hx-balance.svg | one shell pass, two tube passes, C = 800 and 1600 W/K, U A = 1600 W/K, 90 and 15 C | 41.585527903 kW by NTU, 41.585527903 kW by LMTD |
| rankine-ts.svg | state 1 | 3.0000 MPa, 350.00 C, h = 3116.06 kJ/kg, s = 6.7449 kJ/(kg K) |
| rankine-ts.svg | state 2 | 0.0100 MPa, 45.81 C, h = 2136.08 kJ/kg, s = 6.7449 kJ/(kg K) |
| rankine-ts.svg | state 3 | 0.0100 MPa, 45.81 C, h = 191.81 kJ/kg, s = 0.6492 kJ/(kg K) |
| rankine-ts.svg | state 4 | 3.0000 MPa, 45.91 C, h = 194.83 kJ/kg, s = 0.6492 kJ/(kg K) |
| rankine-ts.svg | cycle | efficiency 0.33444, vapour fraction 0.8128 after the turbine |
| rankine-pressure.svg | 600 C, ideal | efficiency 0.2988 at 0.5 MPa, 0.4322 at 16 MPa |
| rankine-pressure.svg | 400 C, ideal | efficiency 0.2600 at 0.5 MPa, 0.3982 at 16 MPa |
| rankine-pressure.svg | 400 C, turbine and pump 0.85 | efficiency 0.2209 at 0.5 MPa, 0.3369 at 16 MPa |
| brayton-ideal.svg | gamma = 5/3 (helium) | simulated efficiency 0.564725 at r = 8, 0.771347 at r = 40 |
| brayton-ideal.svg | gamma = 1.4 (air) | simulated efficiency 0.447955 at r = 8, 0.651447 at r = 40 |
| brayton-ideal.svg | gamma = 1.3 (burnt gas) | simulated efficiency 0.381137 at r = 8, 0.573132 at r = 40 |
| brayton-work.svg | no losses | best ratio 20.812, 574.57 kJ/kg, efficiency 0.5799 |
| brayton-work.svg | compressor 0.80, turbine 0.85 | best ratio 10.598, 349.50 kJ/kg, efficiency 0.3347 |
