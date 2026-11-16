# Kron: an exact, validated, fast N-1 contingency engine

Read NOTES.md first when picking up the work: where things stand and what is next.
docs/ROADMAP.md lists what is left, as tasks with a gate each.

## Where the project stands (2026-11-11)
The owner is an electrical engineering student who does not code; the project is AI-built and
stays that way. Goal: one real problem (AC N-1 contingency analysis) solved exactly, validated
against reference tools, and fast; proof of depth for employers (performance, correctness, clean
engineering), runnable and checkable by a reviewer in 5 minutes.

Kron started (2026-11-11) from the load flow and N-1 of GridLens, the owner's browser grid
simulator (`haki-overflow/gridlens-workspace`, a separate side project). Kron is the main project.
The name: Kron reduction, the classic network-reduction method.

## Plan (agreed with the owner) and where it stands
1. Done: the Python engine (load flow, N-1, readers, tests) brought over on its own.
2. Done: a one-command benchmark against pandapower and lightsim2grid (`bench/run.py`),
   published with the numbers where Kron loses.
3. Done: every outage of twelve MATPOWER cases (up to 9,241 buses) checked against MATPOWER
   itself (docs/VALIDATION_N1.md for the Python engine, docs/VALIDATION_CPP.md for the C++ one).
4. Done: the C++ engine and the program `kron`, built to docs/DESIGN.md; section 13 of that
   file records the gates and what differs from the plan. Threads included.
5. Done since: only new violations are reported, an HTML report, kron.exe for Windows,
   generator outages (docs/VALIDATION_GEN.md).
   Not started: generator Q limits in the C++ engine, N-2, the GPU study. See NOTES.md for the order
   suggested; agree it with the owner first.

Measured numbers: docs/BENCHMARK.md (made by `python bench/run.py --large --write`).

## Rules
- Do not change solver maths unless asked. After a refactor, show old and new outputs match.
- No performance or accuracy claim in the README without a script in the repo that reproduces it.
- Say plainly what is not validated.
- Dependencies: Python: numpy, scipy, pandas, pytest (bench/ has its own list). C++: KLU only.
  Ask before adding one.
- Commits: authored and committed as the owner, with no Claude attribution lines in the message
  (owner's instruction). In a fresh clone set `git config --local user.name` / `user.email` to
  the owner's GitHub identity before committing; ask the owner for it if it is not set.
- Keep NOTES.md current: update it at the end of each step and before a long session's memory
  is compacted (where the work stands, what was learned, what is next).
- Write for a reader who is not a programmer: plain words in the README, docs and messages.

## Layout
```
cpp/include/kron/  case.hpp (the case, the MATPOWER reader), network.hpp (Ybus, the Jacobian
                   pattern, bridges), lu.hpp (KLU factorises, own triangular solves),
                   engine.hpp (the load flow and N-1)
cpp/src/           reader.cpp, network.cpp, lu.cpp, engine.cpp
cpp/app/kron.cpp   the program: kron n1 | pf | dump | version
cpp/app/report.html  the page of `kron n1 --report`, built into the program by CMake; after
                   changing it, render it in a browser (light, dark, phone width) and look
cpp/tests/         test_kron.cpp -> kron_tests (run by ctest)
kron.py            thin Python wrapper around the program
solver.py          the Python reference engine: ybus_sparse, newton_raphson, dc_loadflow,
                   solve_with_qlimits; fast_decoupled and gauss_seidel as cross-checks
studies.py         N-1 by its plain definition (contingency, outage, solve_supplied, overloads)
n1.py              the fast exact N-1 in Python: Grid, Jacobian, first_step (Woodbury), cut_sets
gridcore.py        prep_case (validation, islands), loadflow (fallback chain), solve_case, CASES
model.py, formats.py   element model; readers (MATPOWER .m, IEEE CDF, CSV)
bench/             run.py (the benchmark; its own requirements.txt),
                   prototype_no_refactor.py (the experiment behind docs/DESIGN.md section 3)
cmake/mingw-w64.cmake, tools/build_windows.sh   kron.exe for Windows, cross-compiled, one file
tools/             matpower_n1.m / .sh (MATPOWER in Octave on every outage), validate_n1.py
                   (Kron against it; --engine build/kron for the C++ program), get_cases.sh,
                   reference_pf.py, validation_report.py (docs/VALIDATION.md)
tests/             python -m pytest -q; tests/test_cpp.py needs build/kron (or KRON_BIN)
```

Build and test everything:
```
cmake -S . -B build && cmake --build build -j && ctest --test-dir build
python -m pytest -q
```

## Data model
- All quantities per unit. Bus table: `Type` (Slack / PV / PQ), `V`, `Pg`, `Qg`, `Pd`, `Qd`,
  `Bs`; optional `Gs`, `Va` (deg), `Qmin`, `Qmax`, `kV`, `Num`, `Name`.
- Line table: `From`, `To` (1-based bus rows), `R`, `X`, `B` (total charging), `Tap`; optional
  `Shift` (deg), `Rate` (MVA, 0 = none), `InService`. Branch model as MATPOWER: the From half
  of the charging sits behind the tap, Yff = (y + jB/2)/a².
- `solve_loadflow(bus, lines, method, tol, init, damp, max_iter)` -> `(res, flows, ok, hist)`.
