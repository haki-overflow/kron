# Validation: Kron's N-1 against MATPOWER, outage by outage

Made by `python tools/validate_n1.py --write`. The reference is MATPOWER 8.0 itself, run
in GNU Octave by `tools/matpower_n1.m` on MATPOWER's own case files: every branch taken
out in turn, the part of the grid still connected to a reference bus solved with `runpf`
(Newton-Raphson to 1e-10 pu, generator Q limits off). Kron solves the same outages on the
same files with its fast N-1 (`n1.py`).

To reproduce: install GNU Octave, unpack MATPOWER 8.0, then for each case
`tools/matpower_n1.sh MATPOWER_DIR OUT_DIR CASE PARTS` (about one part per 150 outages)
and `python tools/validate_n1.py OUT_DIR MATPOWER_DIR/data --write`. MATPOWER needs about
an hour on four cores for the 9,241-bus case.

Kron stops when the largest power mismatch is below a tolerance. The voltage columns show
the largest difference in |V| from MATPOWER over every outage both solved and every bus
still supplied, at Kron's default tolerance (1e-8 pu) and at a tighter one (1e-10 pu).

| Case | Buses | Outages | Split the grid | Solved by both | \|V\| difference, 1e-8 | \|V\| difference, 1e-10 |
|---|---:|---:|---:|---:|---:|---:|
| case9 | 9 | 9 | 2 | 8 | 2.8e-09 | 2.5e-11 |
| case14 | 14 | 20 | 1 | 20 | 2.2e-09 | 4.3e-11 |
| case24_ieee_rts | 24 | 38 | 1 | 38 | 1.1e-09 | 1.2e-11 |
| case30 | 30 | 41 | 3 | 41 | 7.8e-09 | 3.5e-11 |
| case39 | 39 | 46 | 10 | 45 | 5.8e-10 | 1.7e-12 |
| case57 | 57 | 80 | 1 | 79 | 1.3e-07 | 6.8e-10 |
| case118 | 118 | 186 | 9 | 186 | 1.7e-09 | 4.1e-11 |
| case300 | 300 | 411 | 85 | 391 | 7.6e-09 | 7.7e-11 |
| case1354pegase | 1,354 | 1,991 | 561 | 1,989 | 1.3e-09 | 9.8e-12 |
| case2383wp | 2,383 | 2,896 | 644 | 2,894 | 3.7e-09 | 4.9e-11 |
| case2869pegase | 2,869 | 4,582 | 778 | 4,582 | 1.3e-09 | 1.7e-11 |
| case9241pegase | 9,241 | 16,049 | 1,665 | 16,039 | 8.1e-09 | 6.7e-11 |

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
outage cuts every other bus off, so there is nothing to solve; Kron reports all of them
as cut off and MATPOWER cannot run a one-bus case.

MATPOWER starts every outage from the solved base case, as Kron does. Started from the
voltages stored in the case file it lands on a second, low-voltage solution for branch
row 2492 of case2383wp (lowest voltage 0.38 pu, against 0.89 pu from the base case or a
flat start): those stored voltages are up to 0.125 pu from the case's own solution.
