# Kron

[![tests](https://github.com/haki-overflow/kron/actions/workflows/tests.yml/badge.svg)](https://github.com/haki-overflow/kron/actions/workflows/tests.yml)

Exact AC **N-1 contingency analysis** for power grids, in C++.

Take each line, transformer or generator out of a grid in turn, solve the AC load flow again,
and report what breaks: low voltages, overloads, buses that lose supply. Every grid operator and planner
runs this study. Kron does it for **every** outage, on the full AC equations, checks every answer
against MATPOWER, and does it fast.

```
$ kron n1 cases/case9241pegase.m --report n1.html
case9241pegase: 9241 buses, 16049 branches in service, 17036 unknowns
N-1: 16049 outages
  solved, grid intact          14374
  solved, grid split            1665   (the part still supplied is solved)
  no load-flow solution           10
time: base case and set-up 0.14 s, N-1 21.6 s on 4 thread(s)
```

(Output abridged.) Add `--report n1.html` for a page to open in a browser:

![The report: outcomes of all 1,991 outages of the 1,354-bus case, the worst ones ranked, and a table to search and sort](docs/report.png)

## Three claims, each with its proof

**1. Every answer is right.** MATPOWER 8.0 solved every branch outage of twelve of its own
cases, 26,349 outages. Kron gives the same verdict for every one of them (solved, solved with
the same buses cut off, or no solution) and the same voltages.

| Case | Outages | Split the grid | Solved by both | No solution in either | Largest \|V\| difference (pu) |
|---|---:|---:|---:|---:|---:|
| 7 cases, 9 to 118 buses | 420 | 27 | 417 | 1 | 1.4e-10 |
| 300 buses | 411 | 85 | 391 | 19 | 5.7e-11 |
| 1,354 buses | 1,991 | 561 | 1,989 | 2 | 1.5e-11 |
| 2,383 buses | 2,896 | 644 | 2,894 | 2 | 9.5e-11 |
| 2,869 buses | 4,582 | 778 | 4,582 | 0 | 1.5e-11 |
| 9,241 buses | 16,049 | 1,665 | 16,039 | 10 | 1.3e-10 |

Three outages leave nothing but the slack bus and are in neither column.
Method and full table: [docs/VALIDATION_CPP.md](docs/VALIDATION_CPP.md).

Generator outages (`--generators`) are checked the same way: all 2,729 of them on the same
twelve cases have MATPOWER's verdict (2,719 solved by both, 10 by neither) and its voltages
within 5.5e-11 pu. One outage per case needs a note, which
[docs/VALIDATION_GEN.md](docs/VALIDATION_GEN.md) gives: when the reference bus loses its only
generator MATPOWER's own solver stops with an error, so the reference applies MATPOWER's
documented rule (the first PV bus becomes the reference) before solving. The cases up to 300
buses are stored in the repository and checked again on every push.

**2. Every outage is answered.** An outage that splits the grid is solved for the part that
still has supply, and the load lost is reported. An outage with no load-flow solution is reported
as such; MATPOWER finds none either for all 34 of them. lightsim2grid, the fastest open tool,
returns nothing for the outages that split the grid: 1,675 of 16,049 on the largest case.

**3. It is fast.** The same network for every tool, full N-1, on a 4-core cloud machine:

| Case | Outages | Kron, 4 cores | Kron, 1 core | lightsim2grid, 1 core | pandapower, 1 core |
|---|---:|---:|---:|---:|---:|
| 118 buses | 186 | under 0.01 s | 0.01 s | 0.02 s | 4.4 s |
| 300 buses | 411 | 0.03 s | 0.10 s | 0.09 s | 10 s |
| 1,354 buses | 1,991 | 0.28 s | 1.0 s | 2.2 s | 57 s |
| 2,869 buses | 4,582 | 1.7 s | 6.4 s | 12 s | 3.0 min |
| 9,241 buses | 16,049 | 22 s | 85 s | 3.1 min | 23 min |

One core against one core, Kron is about twice as fast as lightsim2grid on the three large
cases (0.52 / 1.4 / 5.3 ms per outage against 1.1 / 2.7 / 11.7 ms) and 16 to 470 times faster
than pandapower, the lead shrinking as the grid grows. On the 300-bus case it is level with
lightsim2grid, a little **slower** in this run (0.24 ms against 0.22 ms): 19 of its outages
have no solution, and Kron tries each again from a flat start before saying so.

pandapower's times above 118 buses are scaled up from 200 sampled outages. Timings on this
shared machine move by 10 to 20 % between runs. Kron stops at a power mismatch of 1e-10 pu, the
other two at 1e-8 pu. Method, every table and the differences between the tools:
[docs/BENCHMARK.md](docs/BENCHMARK.md).

## Try it in five minutes

**On Windows, without building anything:** download `kron-windows-x64.zip` from the
[latest release](https://github.com/haki-overflow/kron/releases/latest), unpack it, and drag a
MATPOWER case file (the zip has `example-case118.m`) onto `kron.exe`. It runs the study, writes
`<case>.n1.html` and `<case>.n1.csv` beside the case, and opens the report in your browser.
`kron.exe` is one 1.4 MB file with nothing to install. It is not signed, so Windows asks once:
"More info", then "Run anyway".

**On Linux or macOS, from source.** Needs a C++17 compiler, CMake and KLU (SuiteSparse).

```
sudo apt-get install -y g++ cmake libsuitesparse-dev      # macOS: brew install cmake suite-sparse
cmake -S . -B build && cmake --build build -j
./build/kron n1 tests/data/case118.m                      # 186 branch outages
./build/kron n1 tests/data/case118.m --generators         # and 54 generator outages
./build/kron tests/data/case118.m                         # the quick way: report in the browser
tools/get_cases.sh && ./build/kron n1 cases/case9241pegase.m --out n1.csv --report n1.html
```

Check it yourself:

```
ctest --test-dir build                                    # C++ unit tests
pip install -r requirements.txt && python -m pytest -q    # 162 tests: the program against
                                                          # MATPOWER's stored answers
pip install -r bench/requirements.txt && python bench/run.py     # the benchmark, about a minute
```

From Python: `import kron; table = kron.n1("cases/case1354pegase.m")`.

## How it works

Newton-Raphson on the full AC equations for every outage, stopped at a power mismatch of
1e-10 pu. What makes it fast is how much work is shared between outages:

- **One pattern, one ordering.** Taking a branch out changes four values of the admittance
  matrix, not where its non-zeros are. The sparsity pattern of the Jacobian and its
  fill-reducing ordering are found once per case.
- **The base case's factors serve nearly every outage.** An outage changes the Jacobian only in
  the rows and columns of the branch's two ends, a low-rank change, so the Woodbury identity
  gives the solve from the base-case LU factors and a dense system of at most 16 unknowns.
  About 97 % of outages on the large cases never need a new factorisation.
- **The first step is free.** At the base-case solution only the two ends of the lost branch
  have a mismatch, so the first correction needs no solve at all.
- **New factors only when needed.** If those steps converge slowly Kron refactorises; if that
  fails it starts flat; if that fails the outage has no solution. A run that has stopped making
  progress is given up early.
- **Only new problems count.** Each outage reports the violations and overloads the base case
  does not already have, so a grid with one low bus does not make every outage look insecure.
- **Bridges found once.** Tarjan's algorithm marks the branches whose outage cuts buses off,
  and which buses.
- **Generator outages on a second pattern.** A bus that loses its last generator stops holding
  its voltage, which adds an unknown. Those outages are solved on a Jacobian pattern with a slot
  for every bus, where a held quantity is an identity row, so a bus can change type without a
  new ordering.
- **Threads.** Outages are independent; each thread has its own workspace. The output is
  identical, bit for bit, for any number of threads.

KLU orders and factorises; the triangular solves are Kron's own, four right-hand sides side by
side. Design and the measurements behind each choice: [docs/DESIGN.md](docs/DESIGN.md).
A plain-language walk through the method: [docs/STUDY_GUIDE.md](docs/STUDY_GUIDE.md).

## What is here

```
cpp/            the engine: reader, Ybus and Jacobian patterns, bridges, LU wrapper, N-1,
                the command-line program and its HTML report, unit tests
kron.py         a thin Python wrapper around the program
solver.py, n1.py, studies.py, gridcore.py, formats.py, model.py
                the Python reference engine the C++ one was checked against
tools/          MATPOWER on every outage (Octave), the comparison, the case downloader
bench/          the benchmark against pandapower and lightsim2grid
tests/          162 tests; MATPOWER's answers for the cases up to 300 buses
docs/           validation, benchmark, design, study guide
```

## Limits

- One element out at a time: no N-2.
- A generator outage is not redispatched: the slack bus makes up the lost power.
- Generators hold their voltage without reactive-power limits in the C++ engine (the Python
  engine has them, not validated against MATPOWER).
- Balanced, steady state. Reads MATPOWER case files only.
- Tested on Linux, macOS and Windows on every push. On Windows a file path with characters
  outside the system's code page may not open.

## How this was written

Kron is written with AI coding agents (Claude Code). I set the direction and the trade-offs and
check the results. The numbers are trusted because they match MATPOWER on every outage, not
because an agent said so.

It grew out of GridLens, a browser grid simulator with ten studies; its load flow and N-1 were
the parts worth going deep on.

## License

BSD 3-Clause, see [LICENSE](LICENSE). Kron links to KLU (SuiteSparse), which is under the
LGPL 2.1 or later; `kron.exe` contains it, and `tools/build_windows.sh` rebuilds the program
with any other version of it. The test cases come from MATPOWER; each file's header names its source.
