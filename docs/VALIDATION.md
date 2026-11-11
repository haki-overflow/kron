# Validation: Kron against MATPOWER

Kron's load flow is checked against MATPOWER, the reference open-source power-flow tool,
on 7 standard MATPOWER cases from 9 to 118 buses. Made by `tools/validation_report.py`;
the same comparison runs in the test suite (`tests/test_reference.py`) on every push.

## How

- **Reference.** MATPOWER's own algorithms (`runpf`, Newton-Raphson to 1e−11, and `rundcpf`),
  run through PYPOWER, its Python port, on the very same `.m` files Kron reads
  (`tools/reference_pf.py`, stored in `tests/data/reference_pf.json`). PYPOWER is a
  development tool only; Kron does not use it.
- **Kron.** Each case is read from its `.m` file with taps and shunts on and solved
  with its sparse Newton-Raphson to 1e−10 (AC) and its DC load flow. Generator P and Q come from
  the element model (`gridcore.solve_case`), shared between the units of a bus as MATPOWER does.
- **Measured.** The largest difference over all buses (|V|, angle, DC angle) and over all
  generators in service (P, Q). Solve time is the fastest of five runs of the AC load flow on
  one core, with the case already read.

## Results

| Case | Buses | Branches | Generators | NR iterations | Solve (ms) | max Δ\|V\| (pu) | max Δangle (°) | max Δangle DC (°) | max ΔP gen (MW) | max ΔQ gen (MVAr) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| case9 | 9 | 9 | 3 | 4 | 6.2 | 5.0e−13 | 5.0e−11 | 4.2e−11 | 4.5e−9 | 3.5e−9 |
| case14 | 14 | 20 | 5 | 4 | 4.7 | 4.3e−13 | 4.6e−11 | 4.8e−11 | 2.1e−9 | 2.7e−9 |
| case24_ieee_rts | 24 | 38 | 33 | 4 | 4.8 | 3.9e−13 | 5.0e−11 | 4.8e−11 | 6.8e−10 | 4.8e−9 |
| case30 | 30 | 41 | 6 | 4 | 4.7 | 4.9e−13 | 5.0e−11 | 5.0e−11 | 3.2e−9 | 4.9e−9 |
| case39 | 39 | 46 | 10 | 4 | 4.7 | 9.9e−13 | 1.4e−10 | 4.9e−11 | 1.3e−9 | 6.3e−9 |
| case57 | 57 | 80 | 7 | 4 | 5.0 | 2.4e−12 | 1.4e−10 | 5.0e−11 | 4.6e−9 | 3.4e−9 |
| case118 | 118 | 186 | 54 | 5 | 5.9 | 5.0e−13 | 4.9e−11 | 5.0e−11 | 1.3e−9 | 4.9e−9 |

Largest difference over every case: |V| 2.4e−12 pu, angle 1.4e−10°,
DC angle 5.0e−11°, generator P 4.6e−9 MW and Q 6.3e−9 MVAr.
The reference file stores angles to 1e−10° and powers to 1e−8 MW, so differences of that
size are the rounding of the stored answers: Kron and MATPOWER agree to round-off.
The test suite fails above |V| 1e−9 pu, angle 1e−7°, DC angle 1e−8°, P and Q 1e−6.

## Notes

- Generators with infinite Q limits: PYPOWER gives no Q (NaN) there, MATPOWER 6+ puts finite
  stand-ins; such a generator is alone at its bus and takes the bus's Q, which the tests check
  against the bus instead.
- Cases above 118 buses (case300, case1354pegase, case2383wp) matched just as closely up to
  v3.3 and were taken out of the suite in v3.4; they come back with the benchmark.
