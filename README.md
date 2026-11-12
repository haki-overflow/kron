# Kron

[![tests](https://github.com/haki-overflow/kron/actions/workflows/tests.yml/badge.svg)](https://github.com/haki-overflow/kron/actions/workflows/tests.yml)

An engine for one power-system study: **N-1 contingency analysis**. Take each line or transformer
out of a grid in turn, solve the AC load flow again, and report what breaks: low voltages,
overloads, buses that lose supply. Every grid operator and planner runs this study.

The aim is an engine that answers **every** outage exactly (a full AC solve, grid-splitting
outages included), checks each answer against reference tools, and is fast.

## Status

Kron grew out of GridLens, a browser grid simulator with ten studies. Its load flow and N-1 were
the parts worth going deep on; they are the starting point here.

| Step | State |
|---|---|
| Python reference engine: load flow and exact N-1 | here, tested |
| Benchmark against pandapower and lightsim2grid, one command | here |
| Every outage checked against MATPOWER itself, up to 9,241 buses | here |
| C++ engine and command-line program | next |
| Multi-core | planned |

## What is here

```
solver.py     sparse Ybus, Newton-Raphson with the analytical Jacobian, DC load flow,
              generator Q limits; Fast Decoupled and Gauss-Seidel as cross-checks
studies.py    N-1 by its plain definition: remove a branch, solve the rest from a flat start
n1.py         the fast exact N-1: one ordering for every outage, a low-rank (Woodbury) first
              step from the base-case factors, bridges found once for grid-splitting outages
gridcore.py   case validation, the load-flow fallback chain
formats.py    readers: MATPOWER .m, IEEE common data format, CSV      model.py  element model
tests/        119 tests; tools/ makes the validation reports; bench/ the benchmark
```

## Validation

**Every outage, against MATPOWER itself.** MATPOWER 8.0 (in GNU Octave) solved every branch
outage of twelve of its own cases, 26,349 outages in all; Kron solved the same outages on the
same files.

| Case | Outages | Split the grid | Solved by both | No solution in either | Largest \|V\| difference (pu) |
|---|---:|---:|---:|---:|---:|
| 7 cases, 9 to 118 buses | 420 | 27 | 417 | 1 | 1.3e-7 |
| 300 buses | 411 | 85 | 391 | 19 | 7.6e-9 |
| 1,354 buses | 1,991 | 561 | 1,989 | 2 | 1.3e-9 |
| 2,383 buses | 2,896 | 644 | 2,894 | 2 | 3.7e-9 |
| 2,869 buses | 4,582 | 778 | 4,582 | 0 | 1.3e-9 |
| 9,241 buses | 16,049 | 1,665 | 16,039 | 10 | 8.1e-9 |

- The verdict is the same for every outage: solved, solved with the same buses cut off, or no
  solution. There is no outage that only one of the two solves. (Three outages leave nothing
  but the slack bus; they are in neither column.)
- The voltage differences are those at Kron's default stopping tolerance (a power mismatch of
  1e-8 pu). At 1e-10 pu every case is within 7e-10 pu, for about 4 % more time.
- One outage of the 2,383-bus case shows why the starting point matters: started from the
  voltages stored in the case file, MATPOWER lands on a second, low-voltage solution (0.38 pu);
  started from the solved base case, as Kron does, it gives Kron's answer (0.89 pu).

Full table, the method and how to reproduce it: [docs/VALIDATION_N1.md](docs/VALIDATION_N1.md).
The cases up to 300 buses are checked again by the test suite on every push.

**The base-case load flow** matches MATPOWER's algorithms (through PYPOWER, its Python port) to
round-off on seven cases: [docs/VALIDATION.md](docs/VALIDATION.md).

Not validated yet: N-1 with generator reactive limits switched on, and outages of generators.

## How fast, and against what

Full N-1 (every line and transformer out in turn), one process, the same network for every tool:

| Case | Outages | Kron | pandapower | lightsim2grid | Answered: Kron / lightsim2grid |
|---|---:|---:|---:|---:|---:|
| 118 buses | 186 | 0.13 s | 3.8 s | 0.01 s | 186 / 177 |
| 1,354 buses | 1,991 | 8.0 s | 60 s | 1.8 s | 1,989 / 1,428 |
| 9,241 buses | 16,049 | 7.4 min | 23 min | 3.1 min | 16,039 / 14,374 |

- Kron (Python today) is 3 to 30 times faster than pandapower and 2.4 to 13 times slower than
  lightsim2grid, which is C++. Closing that gap is what the C++ engine is for.
- lightsim2grid gives no result for the outages that split the grid (9 to 1,665 per case here).
  Kron solves the part that is still supplied, as pandapower does.
- On the three largest cases Kron and lightsim2grid agree within 8e-9 pu on every outage both
  answer, and Kron and pandapower within 1.6e-7 pu on the outages sampled.

All five cases, the method and the differences between the tools:
[docs/BENCHMARK.md](docs/BENCHMARK.md). Reproduce with `python bench/run.py`.

## Run it

Needs Python 3.

```
pip install -r requirements.txt
python -m pytest -q                    # 119 tests, about 20 s
python tools/validation_report.py      # the comparison with MATPOWER

pip install -r bench/requirements.txt
python bench/run.py                    # the benchmark, about a minute (--large: all five cases)
```

## How this was written

Kron is written with AI coding agents (Claude Code). I set the direction and the trade-offs
and check the results. The numbers are trusted because they match reference tools, not because
an agent said so.

## License

BSD 3-Clause, see [LICENSE](LICENSE).
