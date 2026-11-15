# Benchmark: Kron against pandapower and lightsim2grid

Made by `python bench/run.py --large --write`. The method is at the top of that file:
the same network for every tool, Newton-Raphson, generator Q limits off, every outage
started from the base-case solution. Kron stops at a power mismatch of 1e-10 pu; pandapower
and lightsim2grid at 1e-8 pu, because lightsim2grid does not reach 1e-10 on the pegase cases.

Kron (C++) is the program `kron`; Kron (Python) is the reference engine `n1.py` it was
checked against.

Machine: Intel(R) Xeon(R) Processor @ 2.10GHz, 4 cores, Linux; Python 3.13.16, numpy 2.4.6, scipy 1.18.1, pandapower 3.5.6, lightsim2grid 1.3.0; 2026-11-15.

## Full N-1: every line and transformer out in turn

| Case | Buses | Outages | Kron (C++), 4 cores | Kron (C++), 1 core | lightsim2grid, 1 core | pandapower, 1 core | Kron (Python), 1 core |
|---|---:|---:|---:|---:|---:|---:|---:|
| case118 | 118 | 186 | 0.00 s | 0.01 s | 0.01 s | 4.71 s | 0.23 s |
| case300 | 300 | 411 | 0.08 s | 0.22 s | 0.16 s | 11.36 s (est.) | 1.08 s |
| case1354pegase | 1,354 | 1,991 | 0.34 s | 1.17 s | 2.17 s | 56.78 s (est.) | 9.62 s |
| case2869pegase | 2,869 | 4,582 | 1.73 s | 6.49 s | 13.01 s | 3.5 min (est.) | 41.09 s |
| case9241pegase | 9,241 | 16,049 | 24.71 s | 98.07 s | 3.5 min | 21.7 min (est.) | 9.3 min |

Per outage, one core:

| Case | Kron (C++) | lightsim2grid | pandapower | Kron (Python) | Kron (C++) against lightsim2grid |
|---|---:|---:|---:|---:|---:|
| case118 | 0.05 ms | 0.06 ms | 25.3 ms | 1.2 ms | 1.2x faster |
| case300 | 0.54 ms | 0.38 ms | 27.6 ms | 2.6 ms | 1.4x slower |
| case1354pegase | 0.59 ms | 1.1 ms | 28.5 ms | 4.8 ms | 1.9x faster |
| case2869pegase | 1.4 ms | 2.8 ms | 45.6 ms | 9.0 ms | 2.0x faster |
| case9241pegase | 6.1 ms | 13.0 ms | 81.0 ms | 34.9 ms | 2.1x faster |

(est.): pandapower ran a random sample of 200 outages; its total is scaled up from that. Run with `--full` to time every outage.

Timings on a shared cloud machine move by 10 to 20 % from run to run.

Where Kron (C++) is slower per outage (case300): 19 of its 411 outages have no load-flow
solution. Before saying so Kron tries each again from a flat start, 30 Newton steps with
new factors every step, and those 19 outages make 85 % of all its factorisations on this
case. lightsim2grid returns nothing for them, nor for the 86 outages that split the grid.

## Outages answered

An outage that splits the grid counts as answered when the part still connected to the
slack bus is solved. The outages Kron does not answer have no load-flow solution; MATPOWER
finds none either on its own copies of these cases (docs/VALIDATION_CPP.md).

| Case | Outages | Split the grid | Kron (C++) | Kron (Python) | pandapower | lightsim2grid |
|---|---:|---:|---:|---:|---:|---:|
| case118 | 186 | 9 | 186 | 186 | 186 of 186 run | 177 |
| case300 | 411 | 86 | 392 | 392 | 191 of 200 run | 306 |
| case1354pegase | 1,991 | 561 | 1,989 | 1,989 | 200 of 200 run | 1,428 |
| case2869pegase | 4,582 | 778 | 4,582 | 4,582 | 200 of 200 run | 3,804 |
| case9241pegase | 16,049 | 1,665 | 16,039 | 16,039 | 200 of 200 run | 14,374 |

The outages lightsim2grid gave no result for:

| Case | No result | Of those, split the grid | Of those, answered by Kron |
|---|---:|---:|---:|
| case118 | 9 | 9 | 9 |
| case300 | 105 | 89 | 86 |
| case1354pegase | 563 | 561 | 561 |
| case2869pegase | 778 | 778 | 778 |
| case9241pegase | 1,675 | 1,665 | 1,665 |

## Do the tools agree?

Largest difference in bus voltage magnitude (pu) between Kron (C++) and each other tool:
in the base case, and over every outage both answered (number of outages in brackets).

| Case | Base, pandapower | Base, lightsim2grid | N-1, Kron (Python) | N-1, pandapower | N-1, lightsim2grid |
|---|---:|---:|---:|---:|---:|
| case118 | 2.6e-07 | 1.4e-02 | 4.1e-11 (186) | 7.0e-07 (186) | 2.3e-02 (177) |
| case300 | 4.6e-06 | 2.1e-02 | 1.2e-10 (392) | 7.6e-05 (191) | 3.0e-02 (306) |
| case1354pegase | 4.2e-14 | 8.6e-14 | 1.2e-11 (1,989) | 2.3e-08 (200) | 1.5e-11 (1,428) |
| case2869pegase | 1.4e-12 | 6.6e-14 | 1.6e-11 (4,582) | 3.8e-08 (200) | 1.5e-11 (3,804) |
| case9241pegase | 4.0e-13 | 5.7e-13 | 1.1e-10 (16,039) | 1.6e-07 (200) | 1.3e-10 (14,374) |

Why case118 and case300 are not equal to round-off (traced on case118):

- pandapower: its copy of the case carries a small series conductance on some branches
  (column BR_G of its branch table, up to 2.8e-4 pu on case118), which the MATPOWER format
  Kron reads has no column for. Kron therefore solves the case without it.
- lightsim2grid: pandapower stores a line with charging between two voltage levels as a
  transformer with a negative magnetising current; lightsim2grid's reader of pandapower
  networks leaves that charging out (four branches on case118), so it solves a slightly
  different network. This does not change how long it takes.

The check that carries the weight is the one against MATPOWER itself, on MATPOWER's own
files: docs/VALIDATION_CPP.md.

## One load flow, flat start

| Case | Kron (Python) | pandapower | lightsim2grid |
|---|---:|---:|---:|
| case118 | 8.3 ms | 30.9 ms | 0.12 ms |
| case300 | 8.8 ms | 25.9 ms | 0.30 ms |
| case1354pegase | 28.6 ms | 38.9 ms | 3.0 ms |
| case2869pegase | 79.0 ms | 41.1 ms | 5.1 ms |
| case9241pegase | 255.1 ms | 97.7 ms | 23.9 ms |

pandapower's time includes turning its network tables into matrices on every call,
which is what a user of `runpp` pays. `kron pf` is not timed here: starting the program
and reading the file take longer than the load flow itself.
