# Validation: the C++ engine against MATPOWER, outage by outage

Made by `python tools/validate_n1.py REFERENCE_DIR MATPOWER_DATA_DIR --engine build/kron
--write`. The reference is the one of [VALIDATION_N1.md](VALIDATION_N1.md): MATPOWER 8.0
in GNU Octave on its own case files, every branch taken out in turn. The C++ program
(`kron n1`) solves the same outages on the same files, to a power mismatch of 1e-10 pu.

| Case | Buses | Outages | Split the grid | Solved by both | Largest \|V\| difference (pu) | Base case (pu) |
|---|---:|---:|---:|---:|---:|---:|
| case9 | 9 | 9 | 2 | 8 | 2.7e-11 | 6.7e-16 |
| case14 | 14 | 20 | 1 | 20 | 2.4e-11 | 4.4e-16 |
| case24_ieee_rts | 24 | 38 | 1 | 38 | 3.2e-11 | 8.9e-16 |
| case30 | 30 | 41 | 3 | 41 | 7.5e-11 | 4.4e-16 |
| case39 | 39 | 46 | 10 | 45 | 3.1e-12 | 5.7e-13 |
| case57 | 57 | 80 | 1 | 79 | 1.4e-10 | 2.0e-12 |
| case118 | 118 | 186 | 9 | 186 | 4.2e-11 | 2.4e-14 |
| case300 | 300 | 411 | 85 | 391 | 5.7e-11 | 9.6e-14 |
| case1354pegase | 1,354 | 1,991 | 561 | 1,989 | 1.5e-11 | 4.7e-14 |
| case2383wp | 2,383 | 2,896 | 644 | 2,894 | 9.5e-11 | 2.0e-13 |
| case2869pegase | 2,869 | 4,582 | 778 | 4,582 | 1.5e-11 | 3.9e-13 |
| case9241pegase | 9,241 | 16,049 | 1,665 | 16,039 | 1.3e-10 | 2.1e-13 |

Where the two did not both give an answer, or cut off different buses:

| Case | Only the slack bus left | Only Kron solved | Only MATPOWER solved | Neither solved | Different buses cut off |
|---|---:|---|---|---|---|
| case9 | 1 | - | - | - | - |
| case14 | - | - | - | - | - |
| case24_ieee_rts | - | - | - | - | - |
| case30 | - | - | - | - | - |
| case39 | 1 | - | - | - | - |
| case57 | - | - | - | 1 (rows 48) | - |
| case118 | - | - | - | - | - |
| case300 | 1 | - | - | 19 (rows 66, 114, 116, 177, 181, 182, ...) | - |
| case1354pegase | - | - | - | 2 (rows 76, 1755) | - |
| case2383wp | - | - | - | 2 (rows 466, 469) | - |
| case2869pegase | - | - | - | - | - |
| case9241pegase | - | - | - | 10 (rows 489, 3898, 7936, 10571, 13782, 15172, ...) | - |

Rows are branch rows of the case file, counted from 1. "Only the slack bus left": the
outage cuts every other bus off, so there is nothing to solve.
