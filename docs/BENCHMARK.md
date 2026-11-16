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
| case118 | 118 | 186 | 0.00 s | 0.01 s | 0.02 s | 4.37 s | 0.22 s |
| case300 | 300 | 411 | 0.03 s | 0.10 s | 0.09 s | 10.06 s (est.) | 1.13 s |
| case1354pegase | 1,354 | 1,991 | 0.28 s | 1.03 s | 2.23 s | 56.91 s (est.) | 7.85 s |
| case2869pegase | 2,869 | 4,582 | 1.71 s | 6.38 s | 12.32 s | 3.0 min (est.) | 35.80 s |
| case9241pegase | 9,241 | 16,049 | 21.60 s | 85.36 s | 3.1 min | 23.0 min (est.) | 7.9 min |

Per outage, one core:

| Case | Kron (C++) | lightsim2grid | pandapower | Kron (Python) | Kron (C++) against lightsim2grid |
|---|---:|---:|---:|---:|---:|
| case118 | 0.05 ms | 0.10 ms | 23.5 ms | 1.2 ms | 1.8x faster |
| case300 | 0.24 ms | 0.22 ms | 24.5 ms | 2.7 ms | 1.1x slower |
| case1354pegase | 0.52 ms | 1.1 ms | 28.6 ms | 3.9 ms | 2.2x faster |
| case2869pegase | 1.4 ms | 2.7 ms | 39.0 ms | 7.8 ms | 1.9x faster |
| case9241pegase | 5.3 ms | 11.7 ms | 86.1 ms | 29.4 ms | 2.2x faster |

(est.): pandapower ran a random sample of 200 outages; its total is scaled up from that. Run with `--full` to time every outage.

Timings on a shared cloud machine move by 10 to 20 % from run to run.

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
| case118 | 7.3 ms | 30.1 ms | 0.12 ms |
| case300 | 9.0 ms | 24.0 ms | 0.29 ms |
| case1354pegase | 26.5 ms | 29.6 ms | 2.5 ms |
| case2869pegase | 56.2 ms | 38.5 ms | 6.1 ms |
| case9241pegase | 253.8 ms | 93.0 ms | 23.9 ms |

pandapower's time includes turning its network tables into matrices on every call,
which is what a user of `runpp` pays. `kron pf` is not timed here: starting the program
and reading the file take longer than the load flow itself.
