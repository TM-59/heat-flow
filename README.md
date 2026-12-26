# heat-flow

Thermal-fluid engineering in C11: conduction, fins, heat exchangers, power cycles and pipe flow, each checked against theory.

Plain C11 with only `libm`. Every law, formula or theorem the code relies on is stated in the theory handbook (`docs/theory`) with a figure, the function that implements it and the test that checks it numerically.

## Status

Work in progress. The first model and the theory handbook skeleton come in M1.

## Planned models

Thermal and fluid engineering: Steady conduction through composite walls, Heat transfer from fins, Transient conduction and the lumped capacitance model, Heat exchangers by LMTD and ε-NTU, Rankine cycle efficiency, Brayton cycle efficiency, Pipe friction and the Moody chart, Pipe networks by the Hardy Cross method, Radiation between surfaces.

## License

MIT, see [LICENSE](LICENSE).
