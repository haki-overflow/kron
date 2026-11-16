# Notes: where the work stands

Kept up to date by the AI agent at the end of each step and before a long session's memory is
compacted, so that a new session (or the owner) can pick the work up from this file alone.
Read with AGENTS.md (the aim, the plan, the rules).

Last updated: 2026-11-16.

## The repositories

| Repository | What it is |
|---|---|
| `haki-overflow/kron` | The main project: this engine. Started 2026-11-11 with a clean history. |
| `haki-overflow/gridlens-workspace` | The old browser simulator (GridLens v3.6), a side project. History cleaned. |
| `haki-overflow/GridLens_v1` | The original GridLens repository, renamed. Can be deleted once the owner is happy. |

## Decisions made with the owner

- One problem, done deeply: exact AC N-1 contingency analysis, validated and fast.
- The engine is C++ only, with a command-line program. Python stays for the validation and
  benchmark scripts and a thin wrapper. The Python engine stays as an independent second
  implementation that the C++ results are tested against.
- Stopping tolerance 1e-10 pu; KLU (LGPL) orders and factorises.
- Licence: BSD 3-Clause.
- Commits show only the owner (author and committer), with no Claude lines in the message. In a
  cloud session that needs `git config --local user.name / user.email` and an unsigned commit
  (`git -c commit.gpgsign=false commit`), because the session's signing key is not the owner's.
- The owner wants to understand both the power-system and the software side, so a study guide is
  written with each phase.
- No deadline pressure: three months or more.
- The owner is not a programmer: explain in plain words, give exact click-by-click steps.

## Done

1. The app was split out to `gridlens-workspace`; the engine was brought here (load flow, N-1,
   readers, 100 tests).
2. Benchmark: `bench/run.py` (see below).
3. Validation against MATPOWER itself, every outage of twelve cases.
4. The C++ engine, validated and benchmarked (see below).

## Step 2, the benchmark: what was learned

`python bench/run.py --large --write` makes `docs/BENCHMARK.md`.

- Every tool gets the network as pandapower ships it. Kron reads pandapower's own solved tables
  (`net._ppc`) as a MATPOWER file.
- Per outage, Kron is 30x faster than pandapower at 118 buses, 7.5x at 1,354 and 3.2x at 9,241;
  it is 13x slower than lightsim2grid (C++) at 118 buses, 4.4x at 1,354 and 2.4x at 9,241.
  Full N-1 on 9,241 buses: Kron 7.4 min, pandapower 23 min (estimated from 200 outages),
  lightsim2grid 3.1 min. One load flow on 9,241 buses: Kron 265 ms, pandapower 95 ms,
  lightsim2grid 35 ms, so Kron's single solve is the slowest of the three there.
- lightsim2grid gives no result for outages that split the grid (confirmed: 561 of its 563
  misses on case1354pegase, all 778 on case2869pegase, 1,665 of 1,675 on case9241pegase are
  grid-splitting outages); Kron and pandapower solve the part still supplied.
- Kron itself has no answer for 19 outages of case300, 2 of case1354pegase and 10 of
  case9241pegase. Not yet known whether those truly have no solution.
- On the three pegase cases the tools agree well: base case within 1e-12 pu; over the outages,
  Kron and lightsim2grid within 8e-9 pu, Kron and pandapower within 1.6e-7 pu.
- The tools do not agree to round-off, and the reasons were traced on case118:
  - pandapower's bundled case118 and case300 carry a small branch conductance (BR_G) that the
    MATPOWER format has no column for: about 1e-7 pu in the base case, up to 1e-4 in outages of
    case300.
  - lightsim2grid's reader drops the charging of branches pandapower stores as transformers with
    a negative magnetising current: about 1e-2 pu. Its timing is still valid.
- So pandapower's bundled case118 and case300 cannot be the reference for a 1e-8 check. Step 3 must use
  MATPOWER itself (Octave) on MATPOWER's own files.
- A mistake to avoid: pandapower with `init="results"` starts from the previous outage's answer,
  not the base case, and then fails or lands elsewhere. The script puts the base-case voltages
  back before each outage.

## Step 3, validation against MATPOWER: done (2026-11-12)

How: `tools/matpower_n1.sh MATPOWER_DIR OUT_DIR CASE PARTS` runs MATPOWER 8.0 in Octave on every
branch outage (`tools/matpower_n1.m`); `python tools/validate_n1.py OUT_DIR MATPOWER_DIR/data
--write --store` compares Kron and writes docs/VALIDATION_N1.md. Octave: `apt-get install
octave`; MATPOWER: matpower8.0.zip from its GitHub releases. Neither is kept in the repo.

Found:
- Verdicts match MATPOWER on all 26,349 outages of twelve cases (9 to 9,241 buses): the same
  outages solved, the same buses cut off, the same outages without a solution (1 on case57, 19
  on case300, 2 on case1354pegase, 2 on case2383wp, 10 on case9241pegase). So Kron's unanswered
  outages are real.
- Outages that leave only the slack bus (1 each on case9, case39, case300): Kron reports every
  other bus cut off; MATPOWER cannot run a one-bus case. Counted separately, not a difference.
- Voltages: within 1.3e-7 pu at Kron's default tolerance (n1.TOL = 1e-8 pu power mismatch; the
  worst is case57, every case above 300 buses is within 8.1e-9), within 7e-10 pu at 1e-10. The
  tighter tolerance costs about 4 % in time (measured on 118, 1,354 and 2,869 buses).
  Recommended to the owner: make 1e-10 the default. Waiting for the owner's answer; n1.TOL is
  still 1e-8.
- case2383wp, branch row 2492: MATPOWER started from the voltages stored in the case file lands
  on a second, low-voltage solution (min V 0.38 pu); started from the solved base case or from
  a flat start it gives Kron's answer (min V 0.89 pu). The case file's stored voltages are up to
  0.125 pu from its solution. The reference script now starts every outage from the solved base
  case. Worth a line in the README: a real example of why the starting point matters.
- Octave's memory grows with every load flow (one run reached 3.5 GB and was killed), so the
  runner splits a case into parts of about 150 outages, each a fresh Octave run.
- MATPOWER takes about 0.2 s per outage at 1,354 buses and 1.3 s at 9,241, so the 9,241-bus
  reference needs about an hour on 4 cores (120 parts).
- A container restart stops background runs but keeps the scratch folder; the runner takes
  PART_LIST="97 98 ..." to redo only the parts that did not finish.

Left for later:
- N-1 with generator Q limits on is not validated against MATPOWER yet.
- Generator outages are not in the engine yet (plan step 5).

## Step 4, the C++ engine: built (2026-11-15)

The owner said "complete the project properly"; both open questions were taken as agreed
(tolerance 1e-10 pu, KLU). What exists:

- `cpp/`: reader, Ybus and Jacobian patterns, bridges, LU wrapper, load flow and N-1 engine,
  the program `kron` (n1, pf, dump, version), unit tests (`kron_tests`). Build:
  `cmake -S . -B build && cmake --build build -j` (needs libsuitesparse-dev).
- Validation: `python tools/validate_n1.py REF_DIR MATPOWER_DATA --engine build/kron --write`
  writes docs/VALIDATION_CPP.md. Same verdict as MATPOWER on all 26,349 outages, |V| within
  1.4e-10 pu.
- Benchmark: `bench/run.py --large --write` now times the C++ engine too. One core per outage:
  0.59 / 1.4 / 6.1 ms at 1,354 / 2,869 / 9,241 buses against lightsim2grid's 1.1 / 2.8 / 13.0;
  slower on case300 (0.54 against 0.38 ms). Four cores: 9,241 buses in 24.7 s.
- Tests: 162 (pytest) plus the C++ unit tests; CI builds the C++ and runs everything on Linux
  and macOS, and runs the program's tests on Windows.
- docs/DESIGN.md section 13 records the gates, what was added to the design and the weak
  points. docs/STUDY_GUIDE.md is the owner's guide with interview questions. `kron.py` is the
  Python wrapper. `tools/get_cases.sh` downloads the large cases into cases/ (not kept in the
  repository: MATPOWER's case files have their own terms).

Learned on the way:
- lightsim2grid does not converge at 1e-10 pu on the pegase cases, so the benchmark runs it and
  pandapower at 1e-8 and Kron at 1e-10.
- This machine's timings move by 10 to 20 % between runs; compare two variants by alternating
  runs, not by one run each.
- gprof does not see time inside libklu; valgrind --tool=callgrind does.
- C++ complex multiplication without -fcx-limited-range is a slow library call.
- KLU's solve is not safe on factors shared between threads (its workspace is inside them).
- pandas.read_csv needs float_precision="round_trip" to read back %.17g exactly.

Second pass, 2026-11-16 (the owner asked to fix problems and improve, then for a UI):
- Fixed: outages without a solution cost about 40 factorisations each. Now a Newton run whose
  best mismatch has not improved by a tenth in 8 steps is given up (Options::patience) and a
  flat start refactors in its own pivot order after the first step. case300: 0.54 -> 0.24 ms
  per outage. All 26,349 verdicts still match MATPOWER.
- Fixed: a duplicated bus number and a NaN in the data gave misleading messages; every data
  error printed the usage text; a test ended in `or True`; the README said "50 to 500 times
  faster than pandapower" (true range in the last run: 16 to 470).
- Added: new_violations and new_overloads per outage (those the base case does not have).
- Added: the HTML report, `kron n1 --report FILE.html` (cpp/app/report.html, embedded by
  CMake; checked in a headless browser in light, dark and phone width). docs/report.png is its
  screenshot for the README.
- Tried 19 broken or unusual case files against the program: no crash.
- Benchmark re-run (docs/BENCHMARK.md): one core per outage 0.52 / 1.4 / 5.3 ms at 1,354 /
  2,869 / 9,241 buses against lightsim2grid's 1.1 / 2.7 / 11.7; case300 0.24 against 0.22;
  9,241 buses on four cores 21.6 s.

Windows, 2026-11-16 (the owner chose "make Kron a Windows app": a kron.exe to download, the
report page as its UI):
- `tools/build_windows.sh SUITESPARSE_DIR` cross-compiles a static kron.exe (MinGW-w64, KLU
  compiled in via the CMake option KRON_KLU_SOURCE) into dist/kron-windows-x64/ with a
  README.txt, an example case and the licences, and zips it. Needs `apt-get install mingw-w64
  zip` and `git clone --depth 1 --branch v7.8.3 https://github.com/DrTimothyAldenDavis/SuiteSparse`.
- `kron CASE.m` is the quick way (drop a case on kron.exe): report and CSV beside the case,
  browser opened, the window waits for Enter. `--no-open` for tests.
- Checked here under Wine (`apt-get install wine64 wine`; run with WINEDEBUG=-all and a
  WINEPREFIX in the scratch folder): all of tests/test_cpp.py passes with KRON_BIN pointing at
  a two-line script that runs `wine kron.exe "$@"`.
- CI (tests.yml): `windows-build` cross-compiles and uploads the folder; `windows-test` runs
  tests/test_cpp.py and the quick way on windows-latest. Both pass.
- release.yml: a tag v* builds the zip and attaches it to that tag's GitHub release.
- Not checked by anyone yet: dropping a file on kron.exe on a real Windows desktop (the browser
  opening, the wait for Enter). Ask the owner to try it.
- Result files are written in binary mode so they are byte-identical on every system.

Audit, 2026-11-16 (the owner asked for a whole-codebase audit on the last day of their plan):
- Clean: address, undefined-behaviour and thread sanitizers on the unit tests, on full N-1
  runs and on 23 broken or unusual case files; -Wall -Wextra -Wpedantic -Wshadow -Wconversion
  (only int-as-index sign conversions, left alone); pyflakes on the Python.
- Fixed: a bus number that is NaN, fractional or above 2^31 was accepted or misreported (and
  the cast was undefined behaviour); a case name longer than about 200 characters broke the
  report's data; a quick run that failed left an empty .n1.html beside the case; --threads
  was echoed back even when fewer were used (now at most four per core); --vmin above --vmax
  was accepted; the engine kept a reference to the caller's case (now a copy); a report file
  name without a folder was passed bare to the system's opener; parallel branches had the same
  name in the report and the terminal (now "a-b (2)").
- Added: `cmake --install` puts kron in bin/.
- Tests: 151 (pytest). How to repeat the sanitizer runs: compile cpp/src/*.cpp with
  cpp/tests/test_kron.cpp or cpp/app/kron.cpp, -O1 -g and -fsanitize=address,undefined (or
  thread), -I cpp/include -I /usr/include/suitesparse -I build/generated, link -lklu.
- The plan handed to the owner is docs/ROADMAP.md.

Generator outages, 2026-11-16 (roadmap task C1, asked for by the owner):
- `kron n1 --generators`; on by default in the quick way. Engine: Options::generators,
  N1Result::gen_outages, Engine::gen_outage. Case keeps the generators in service
  (gen_bus, gen_p, gen_q, gen_v, gen_file_row). A second pattern PU with a slot for every bus;
  Impl::solve_gen. The work-space routines read their pattern and schedule from the Work.
- Reference: `WHAT=gen tools/matpower_n1.sh ...` writes <case>_gen.<part>.*; compare with
  `python tools/validate_n1.py REF DATA --engine build/kron --generators --write [--store]`.
  MATPOWER needs about 10 minutes on four cores for all twelve cases.
- Result: 2,729 generator outages, same verdict as MATPOWER for each (10 solved by neither),
  |V| within 5.5e-11 pu. docs/VALIDATION_GEN.md.
- Found: MATPOWER 8.0's runpf stops with an index error when the reference bus has no
  generator in service, although its bustypes() says the first PV bus takes over. The
  reference script makes that change of types itself. Say so wherever the result is quoted.
- kron.py with voltages=True used to take "the first *.vm.f64 file"; with generators there are
  two, so it now reads both by name.
- Tests: 162 (pytest); the generator answers for the cases up to 300 buses are stored as
  tests/data/n1_matpower/<case>_gen.npz.

What could come next (nothing is promised to the owner):
- Generator Q limits in the C++ engine, validated against MATPOWER with enforce_q_lims.
- A low-rank route for generator outages that change a bus type (one row and one column).
- Fewer steps per outage (quasi-Newton on the base factors) or sparse-right-hand-side solves.
- Signing kron.exe; ready-made programs for Linux and macOS; a pip-installable wheel.
- N-2 with screening; the GPU study.

## Open items

- `gridlens-workspace`: its automatic test run on GitHub was failing (red X); not looked at.
- Fast Decoupled and Gauss-Seidel are still in solver.py as cross-checks of the Python engine.
- GPU attempt: no GPU in the cloud sessions; needs a machine with one (the owner's, or a free
  Colab / Kaggle notebook).
