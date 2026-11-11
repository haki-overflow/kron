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
| Every outage checked against MATPOWER itself, up to 9,241 buses | next |
| C++ engine and command-line program | planned |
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
tests/        100 tests; tools/ makes the validation report; bench/ the benchmark
```

## Validation

The load flow is checked on every push against MATPOWER's algorithms (run through PYPOWER, its
Python port) on seven standard cases from 9 to 118 buses. Largest differences: |V| 2.4e-12 pu,
angle 1.4e-10°, generator P and Q 6e-9 MW / MVAr, which is the rounding of the stored reference.
Table and method: [docs/VALIDATION.md](docs/VALIDATION.md).

The fast N-1 is checked against the plain definition in `studies.py` on the same cases.

Not done yet: a check against MATPOWER itself (not its port), cases above 118 buses, and a check
of the N-1 results against an outside tool.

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
python -m pytest -q                    # 100 tests, about 20 s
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
