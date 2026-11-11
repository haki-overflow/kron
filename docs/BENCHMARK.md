# Benchmark: Kron against pandapower and lightsim2grid

Made by `python bench/run.py --write`. The method is at the top of that file: the same
network for every tool, one process, Newton-Raphson to 1e-8 pu, generator Q limits off,
every outage started from the base-case solution.

Machine: Intel(R) Xeon(R) Processor @ 2.10GHz, 4 cores, Linux; Python 3.13.16, numpy 2.4.6, scipy 1.18.1, pandapower 3.5.6, lightsim2grid 1.3.0; 2026-11-11.

## Full N-1: every line and transformer out in turn

| Case | Buses | Outages | Kron | pandapower | lightsim2grid |
|---|---:|---:|---:|---:|---:|
| case118 | 118 | 186 | 0.13 s | 3.84 s | 0.01 s |
| case300 | 300 | 411 | 1.00 s | 8.56 s (est.) | 0.09 s |
| case1354pegase | 1,354 | 1,991 | 8.01 s | 60.01 s (est.) | 1.83 s |
| case2869pegase | 2,869 | 4,582 | 33.13 s | 3.0 min (est.) | 11.41 s |
| case9241pegase | 9,241 | 16,049 | 7.4 min | 23.4 min (est.) | 3.1 min |

Per outage:

| Case | Kron | pandapower | lightsim2grid |
|---|---:|---:|---:|
| case118 | 0.68 ms | 20.7 ms | 0.05 ms |
| case300 | 2.4 ms | 20.8 ms | 0.21 ms |
| case1354pegase | 4.0 ms | 30.1 ms | 0.92 ms |
| case2869pegase | 7.2 ms | 39.0 ms | 2.5 ms |
| case9241pegase | 27.6 ms | 87.3 ms | 11.6 ms |

(est.): pandapower ran a random sample of 200 outages; its total is scaled up from that. Run with `--full` to time every outage.

## Outages answered

An outage that splits the grid counts as answered when the part still connected to the
slack bus is solved.

| Case | Outages | Split the grid | Kron | pandapower | lightsim2grid |
|---|---:|---:|---:|---:|---:|
| case118 | 186 | 9 | 186 | 186 of 186 run | 177 |
| case300 | 411 | 86 | 392 | 191 of 200 run | 306 |
| case1354pegase | 1,991 | 561 | 1,989 | 200 of 200 run | 1,428 |
| case2869pegase | 4,582 | 778 | 4,582 | 200 of 200 run | 3,804 |
| case9241pegase | 16,049 | 1,665 | 16,039 | 200 of 200 run | 14,374 |

The outages lightsim2grid gave no result for:

| Case | No result | Of those, split the grid | Of those, answered by Kron |
|---|---:|---:|---:|
| case118 | 9 | 9 | 9 |
| case300 | 105 | 89 | 86 |
| case1354pegase | 563 | 561 | 561 |
| case2869pegase | 778 | 778 | 778 |
| case9241pegase | 1,675 | 1,665 | 1,665 |

## Do the tools agree?

Largest difference in bus voltage magnitude (pu) between Kron and each tool: in the
base case, and over every outage both answered (number of outages in brackets).

| Case | Base, pandapower | Base, lightsim2grid | N-1, pandapower | N-1, lightsim2grid |
|---|---:|---:|---:|---:|
| case118 | 2.6e-07 | 1.4e-02 | 7.0e-07 (186) | 2.3e-02 (177) |
| case300 | 4.6e-06 | 2.1e-02 | 7.6e-05 (191) | 3.0e-02 (306) |
| case1354pegase | 4.0e-14 | 5.6e-14 | 2.3e-08 (200) | 1.3e-09 (1,428) |
| case2869pegase | 1.4e-12 | 7.5e-14 | 3.8e-08 (200) | 1.3e-09 (3,804) |
| case9241pegase | 2.9e-13 | 3.1e-13 | 1.6e-07 (200) | 8.1e-09 (14,374) |

Why they are not equal to round-off (traced on case118):

- pandapower: its copy of the case carries a small series conductance on some branches
  (column BR_G of its branch table, up to 2.8e-4 pu on case118), which the MATPOWER format
  Kron reads has no column for. Kron therefore solves the case without it.
- lightsim2grid: pandapower stores a line with charging between two voltage levels as a
  transformer with a negative magnetising current; lightsim2grid's reader of pandapower
  networks leaves that charging out (four branches on case118), so it solves a slightly
  different network. This does not change how long it takes.

A check of every outage against MATPOWER itself, on MATPOWER's own files, is the next step.

## One load flow, flat start

| Case | Kron | pandapower | lightsim2grid |
|---|---:|---:|---:|
| case118 | 4.1 ms | 19.3 ms | 0.06 ms |
| case300 | 8.0 ms | 20.6 ms | 0.27 ms |
| case1354pegase | 26.8 ms | 35.5 ms | 1.8 ms |
| case2869pegase | 54.5 ms | 52.9 ms | 4.5 ms |
| case9241pegase | 265.4 ms | 95.3 ms | 34.7 ms |

pandapower's time includes turning its network tables into matrices on every call,
which is what a user of `runpp` pays.
