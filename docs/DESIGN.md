# Design: the C++ engine

Status: built, 2026-11-15 (milestones M0 to M4; section 13 says what was built, what was
measured and where the result differs from this plan). Sections 1 to 12 are the design as it
was proposed on 2026-11-12, kept as written.

## 1. What is being built

A C++ library and a command-line program, `kron`, that reads a MATPOWER case file and runs an
exact AC N-1: every branch (line or transformer) taken out in turn, the AC load flow solved again
for each, and the result reported. No Python is needed to build or run it.

What "exact" means here, and must stay true:

- every outage is solved on the full AC equations to a stated tolerance, not screened or
  approximated;
- an outage that splits the grid is answered: the part still connected to a slack bus is solved
  and the buses cut off are reported;
- an outage with no solution is reported as such, never dropped silently.

Out of scope for this design (later, each with its own note): generator Q limits inside N-1,
generator outages, N-2, GPU.

## 2. What it is measured against

Both yardsticks already exist in the repository; no milestone is done until it passes them.

**Correctness** (`tools/validate_n1.py`, docs/VALIDATION_N1.md): MATPOWER 8.0's answer to all
26,349 branch outages of twelve cases. The C++ engine must give the same verdict for every outage
and |V| within 1e-8 pu at a tolerance of 1e-10 pu. The Python engine passes this today.

**Speed** (`bench/run.py`, docs/BENCHMARK.md), per outage, one core, 4-core cloud machine:

| Case | Kron (Python) | lightsim2grid | Outages lightsim2grid does not answer |
|---|---:|---:|---:|
| 1,354 buses | 4.0 ms | 0.92 ms | 563 of 1,991 |
| 2,869 buses | 7.2 ms | 2.5 ms | 778 of 4,582 |
| 9,241 buses | 27.6 ms | 11.6 ms | 1,675 of 16,049 |

Targets, not promises. If one is missed, the README says so with the measured number.

- T1: every outage answered, one core, per outage at or below lightsim2grid on the three cases.
- T2: half of lightsim2grid's time per outage on the three cases.
- T3: full N-1 of the 9,241-bus case in under 60 s on 4 cores (lightsim2grid: 3.1 min, one core).

## 3. Where the time goes today

Measured on the Python engine (`n1.py`), per outage:

| | 1,354 buses | 9,241 buses |
|---|---:|---:|
| Unknowns in the Jacobian | 2,447 | 17,036 |
| Factorisations per outage | 1.06 | 1.06 |
| One factorisation (SuperLU) | 1.34 ms | 11.5 ms |
| One solve with the factors | 0.29 ms | 2.0 ms |
| First step from the base factors (Woodbury) | 0.75 ms | 4.7 ms |
| Jacobian values | 0.13 ms | 1.4 ms |
| Total | 3.9 ms | 27.4 ms |

One factorisation per outage is the largest single cost, then the solves.

**Can the factorisation be avoided altogether?** `bench/prototype_no_refactor.py` takes every
Newton step of an outage with the base-case factors plus a low-rank correction for the outage,
and falls back to the normal path when that converges too slowly:

| Case | Outages solved with no new factorisation | Steps (mean; 90 % within) |
|---|---:|---:|
| case118 | 96.8 % | 5.4; 8 |
| case300 | 76.6 % | 6.4; 9 |
| case1354pegase | 96.9 % | 5.1; 8 |
| case2869pegase | 97.6 % | 5.0; 7 |
| case9241pegase (every 8th outage) | 96.6 % | 4.8; 8 |

Same verdicts and the same voltages (within 1e-8 pu) as the normal path. So about 97 % of
outages on realistic grids need only solves, about five of them, plus one small set-up. Whether
that beats "one new factorisation and two solves" depends on how much cheaper a solve is than a
factorisation in the C++ solver, which is not known until it is measured. The design therefore
builds both and lets the benchmark choose (milestone M2).

## 4. Structure

```
cpp/
  include/kron/   case.hpp      the case as flat arrays (section 5)
                  reader.hpp    MATPOWER .m -> Case
                  ybus.hpp      branch admittances, sparse Ybus with fixed pattern
                  jacobian.hpp  Jacobian in one fixed sparsity pattern and ordering
                  lu.hpp        thin interface over the sparse LU (section 6)
                  newton.hpp    one load flow on a given Ybus and set of free unknowns
                  islands.hpp   bridges and the buses each one cuts off
                  n1.hpp        the contingency engine
  src/            one .cpp per header
  app/kron.cpp    the command-line program
  tests/          unit tests of each piece (doctest, single header)
tests/            pytest: the C++ program against the Python engine and MATPOWER's answers
```

Rules: C++17, CMake, no global state, no allocation inside the per-outage loop (each thread owns
one workspace sized at set-up), every public function documented with its units and index base.
One external dependency, the sparse LU; anything else needs the owner's agreement.

## 5. Data

Everything per unit, 0-based rows in file order, structure of arrays:

- **Case**: `n_bus`, `n_branch`, base MVA; per bus: type (slack / PV / PQ), voltage set-point,
  P and Q injected (generation minus load), shunt G and B, the file's bus number; per branch:
  from, to, R, X, B, tap, shift, rating, in service.
- **Ybus**: compressed sparse rows with every diagonal stored, values complex. For each branch,
  the four positions its admittances occupy, so that taking it out is four subtractions on a
  copy of the values, with no change of pattern.
- **Jacobian**: one pattern for the whole run, as in `n1.Jacobian`: every non-slack bus has an
  angle slot and a magnitude slot; a slot that a solve holds fixed (a PV bus's magnitude, both
  slots of a bus that is cut off) becomes an identity row and column. One fill-reducing ordering
  serves every outage.

The reader must reproduce `formats.read_matpower` + `gridcore.prep_case` exactly (generators
summed per bus, bus types, branch model with the From half of the charging behind the tap). Test:
identical tables from both readers on all twelve cases.

## 6. The sparse LU

Use **KLU** (SuiteSparse), the solver built for circuit and power-grid matrices and the one
lightsim2grid uses, behind `lu.hpp`: `analyze` once (ordering and symbolic factorisation),
`factor`, `refactor` (new values, same pattern and pivots), `solve`. Licence: LGPL-2.1-or-later,
linked as a library; state it in the README and confirm the terms before the first release that
ships a binary.

`lu.hpp` hides KLU so a second implementation can stand beside it later: Kron's own left-looking
LU with solves that exploit sparse right-hand sides (a unit vector reaches only part of the
factors). That is where a further gain over KLU would come from, and it is the piece that would
show the most depth. It is optional (M5) and only worth doing if the M2 profile says solves
dominate.

## 7. The algorithm

Set-up, once per case: read, build Ybus and the branch positions, find the bridges and the buses
each cuts off (Tarjan, as `n1.cut_sets`), solve the base case, analyse and factorise its
Jacobian `J0`.

Per outage, in a thread's own workspace:

1. Copy the Ybus values, subtract the branch's four admittances. Mark the slots of buses cut off
   as fixed.
2. Start from the base-case voltages (cut-off buses at zero).
3. Iterate until the largest power mismatch on the free slots is below the tolerance:
   - **Strategy A, refactor**: step 1 from `J0` and a low-rank (Woodbury) correction, since the
     outage changes `J0` only in the rows and columns of the branch's ends; later steps
     refactorise the Jacobian at the current point, reusing the factors once the mismatch is
     small and falling fast. This is what `n1.py` does.
   - **Strategy B, no refactor**: every step from `J0` and the same low-rank correction, set up
     once per outage. If the mismatch stops falling by half per step, switch to A.
4. Not converged within the iteration limit: solve again from a flat start with A, as
   `studies.outage` does. Still not converged: report "no solution".
5. Write the result: verdict, buses cut off, lowest voltage, violations, overloads.

The answers do not depend on the strategy: both stop on the same full AC mismatch. Only the
time differs.

Tolerance: 1e-10 pu by default (the validation shows 1e-8 leaves voltages within 1.3e-7 pu and
1e-10 within 7e-10 pu, for about 4 % more time in the Python engine).

## 8. Threads

Outages are independent. The base-case data and `J0`'s factors are shared read-only; each thread
has its own Ybus values, Jacobian values, factors for strategy A and vectors. Outages are handed
out in chunks from a shared counter; results go to a preallocated slot per outage, so the output
does not depend on the number of threads. Check before relying on it: that KLU's solve may be
called from several threads on the same factors, each with its own work arrays.

## 9. The command-line program

```
kron pf  case.m                      one load flow: voltages, losses, iterations
kron n1  case.m [--threads N] [--tol 1e-10] [--vmin 0.95 --vmax 1.10]
                [--out results.csv] [--voltages v.f64]
kron version
```

`--voltages` writes |V| per outage in the same layout as `tools/matpower_n1.m`, so
`tools/validate_n1.py` can compare the C++ engine with MATPOWER unchanged. Results table: one
row per outage, the columns of `n1.COLUMNS`. Exit code 0 when the run completed (outages without
a solution are results, not errors); non-zero for a file that cannot be read or a base case that
does not solve, with a message in plain words.

## 10. Milestones

Each ends with its gate measured and written into docs/, and NOTES.md updated.

| | Build | Gate |
|---|---|---|
| M0 | CMake project, reader, Ybus, `kron pf`; CI builds and tests on Linux | Reader tables identical to Python's on 12 cases; base-case \|V\| within 1e-9 pu of MATPOWER on 12 cases |
| M1 | N-1 the plain way: new factorisation every Newton step, bridges and islands, results table, `--voltages` | Same verdict as MATPOWER on all 26,349 outages; \|V\| within 1e-8 pu; time per outage recorded beside lightsim2grid |
| M2 | Reuse between outages: strategies A and B, chosen by measurement | M1's gate still passes; T1 met, T2 reported |
| M3 | Threads | Identical output for 1, 2 and 4 threads; speed-up on 4 cores reported; T3 reported |
| M4 | Release: binaries for Linux, Windows and macOS, thin Python wrapper, `bench/run.py` gains a C++ column, README and 5-minute demo | A fresh machine reproduces the validation of the small cases and the benchmark of the default cases in 5 minutes |
| M5 (optional) | Own sparse LU with sparse right-hand sides | Only if M2's profile shows solves dominate; must beat KLU on the benchmark to be kept |

Who does what: M2 (and M5) need the most judgement; M0, M1, M3 and M4 are implementation against
fixed tests.

## 11. Risks

- **lightsim2grid stays faster per outage.** Possible: it is well written and uses the same
  solver. Kron's claim is then "every outage answered and verified, at comparable speed, and
  faster on several cores", and the README says exactly that.
- **KLU and threads.** If its solve is not safe on shared factors, each thread factorises `J0`
  once for itself: more memory and a one-off cost per thread, no change to the design.
- **Outages that cut off many buses** change many slots, so the low-rank correction does not
  apply (the Python engine's limit is 16 slots). They take strategy A with a fresh
  factorisation. They are few (4 of 411 on case300, none on the pegase cases).
- **Windows build of SuiteSparse.** Use a package manager's build (vcpkg or conda-forge) in CI;
  if that proves fragile, M5's own LU removes the dependency.

## 12. Open questions for the owner

1. Default tolerance 1e-10 pu instead of 1e-8 (recommended).
2. KLU as the solver, under LGPL, stated in the README (recommended).

## 13. What was built (2026-11-15)

The owner agreed to both open questions: the tolerance is 1e-10 pu and KLU is the solver.

**Gates**

| | Gate | Result |
|---|---|---|
| M0 | Reader identical to Python's; base case within 1e-9 pu of MATPOWER | Passed: tables identical on the 8 stored cases (tests/test_cpp.py); base case within 2e-12 pu on 12 cases |
| M1 | Same verdict as MATPOWER on all 26,349 outages; \|V\| within 1e-8 pu | Passed: same verdict on every outage, \|V\| within 1.4e-10 pu (docs/VALIDATION_CPP.md) |
| M2 | T1: at or below lightsim2grid per outage on the three large cases. T2: half its time | T1 passed. T2: 0.52 / 1.4 / 5.3 ms against 1.1 / 2.7 / 11.7 ms, so 0.47, 0.52 and 0.45 of its time: met on two of the three, just missed on the 2,869-bus case. Level with lightsim2grid on case300 (0.24 against 0.22 ms) |
| M3 | Identical output for 1, 2 and 4 threads; T3: 9,241 buses under 60 s on 4 cores | Passed: byte-identical files (tests/test_cpp.py); 21.6 s, 4.0 times the one-core speed |
| M4 | Wrapper, benchmark column, README, 5-minute path | Done: built from source on Linux and macOS, a ready-made `kron.exe` for Windows, an HTML report (`--report`) |
| M5 | Own sparse LU | Not done as planned; see "own solves" below |

Numbers: docs/BENCHMARK.md (one run of `bench/run.py --large` on a shared 4-core machine; they
move by 10 to 20 % between runs).

**Strategy A or B (section 7).** Measured on one core, per outage, with the first C++ version:

| | 1,354 buses | 2,869 buses | 9,241 buses |
|---|---:|---:|---:|
| B: base-case factors throughout (`--base-steps 12`) | 0.77 ms | 1.88 ms | 7.4 ms |
| A as in n1.py: first step from the base factors, then new ones (`--base-steps 1`) | 0.94 ms | 2.40 ms | 9.5 ms |
| New factors at every step (`--base-steps 0`), the plain way | 1.12 ms | 2.81 ms | 11.5 ms |

B is the default. With it about 6.2 Newton steps and 0.09 new factorisations are made per
outage on the large cases. The plain way lands on lightsim2grid's time, which fits: it is what
lightsim2grid does.

**What was added to the design**

- *The first step needs no solve.* At the base-case solution the mismatch is zero except at the
  slots M, so J0^-1 f is a combination of the columns of Z already computed.
- *Own triangular solves on KLU's factors.* KLU orders and factorises (no block triangular
  form, no row scaling, so P A Q = L U); the factors are copied into plain compressed columns
  and solved by Kron, four right-hand sides side by side, skipping columns whose right-hand side
  is still zero. Measured against KLU's own solve in alternating runs: 12 to 15 % less time per
  outage. This also settles the thread question of section 8: KLU keeps its solve workspace
  inside the factors, so each thread factorises the base case for itself.
- *Phasors are turned, not recomputed.* e^{j angle} is multiplied by e^{-j change} (a short
  series below 0.03 rad) at each step instead of a sine and a cosine per bus.
- *`-fcx-limited-range`.* Without it every complex product was a library call checking for
  infinities.
- *Ybus is changed in place.* Each thread keeps one copy, changes four entries for an outage
  and puts them back.

**Where the code differs from section 4.** Fewer, larger files: `case.hpp` (the case and the
reader), `network.hpp` (Ybus, the Jacobian pattern, the bridges), `lu.hpp`, `engine.hpp` (the
load flow and N-1). The unit tests use a small macro of their own, not doctest. The program has
two more commands and options than section 9: `kron dump` (the case as read, for the reader
test), `--base-steps` and `--top`.

**Where the time goes now** (case2869pegase, one core, by instruction count before the own
solves): about half in the triangular solves, about 40 % in Kron's own loops (mismatch, vector
updates, results), the rest in copies.

**Known weak points**

- An outage without a solution is still the most expensive kind. At first each cost about 40
  factorisations (10 warm steps, then 30 from a flat start with pivoting), and on case300 the
  19 such outages made 85 % of all factorisations. Since 2026-11-16 a Newton run whose best
  mismatch has not improved by a tenth in 8 steps is given up, and a flat start keeps its pivot
  order after the first step: case300 went from 2.2 to 1.3 factorisations per outage and from
  0.54 to 0.24 ms. The traces behind the rule: every run that converges from a flat start
  improves at nearly every step and is done within 10; the ones without a solution wander for
  all 30. It is a rule of thumb, not a proof, so it is checked the only way that counts: every
  verdict still matches MATPOWER on all 26,349 outages. MATPOWER's own default gives up after
  10 steps.
- The triangular solves are bound by memory access. A real gain needs solves that exploit the
  sparsity of the right-hand side and of the part of the answer that is used, or fewer steps
  (a quasi-Newton update on top of the base factors); neither was tried.
- Not in the engine: generator Q limits, redispatch after a generator outage, N-2.
- No ready-made programs for Linux or macOS (they build from source in under a minute).

**Added on 2026-11-16**

- *New violations.* Each outage reports the buses outside the voltage limits and the branches
  above their rating that are not so in the base case; the summary, the ranking and the report
  use those. A base case with one low bus no longer makes every outage look insecure.
- *The report.* `kron n1 --report FILE.html` writes one self-contained page (cpp/app/report.html,
  built into the program as a string by CMake, the results put in as JSON): the split of the
  outcomes, the worst outages by load lost, new violations and new overloads, and a table of
  every outage to filter, search and sort. No server and nothing to install.
- *Messages.* A bus number that appears twice and a value that is not a finite number are named
  as such; the usage text is shown only for a wrong command line.

**Windows (2026-11-16)**

- *One file.* `tools/build_windows.sh` cross-compiles `kron.exe` on Linux with MinGW-w64
  (posix threads) and, with `KRON_KLU_SOURCE`, compiles KLU, BTF, AMD and COLAMD from a
  SuiteSparse source tree into it, linked statically: 1.4 MB, needing only KERNEL32, SHELL32
  and msvcrt, which every Windows has. The risk named in section 11 (SuiteSparse on Windows)
  is avoided by not needing a Windows build of SuiteSparse at all.
- *The quick way.* `kron CASE.m`, which is what dropping a file on `kron.exe` does: the N-1,
  `CASE.n1.html` and `CASE.n1.csv` beside the case (the temporary folder if that place cannot
  be written to), the report opened in the browser. When the program owns its console window
  it waits for Enter before the window closes, also after an error.
- *Tested.* All of tests/test_cpp.py passes on `kron.exe` under Wine here, and on a Windows
  machine in CI on every push, with the quick way run there too. Not tested: the browser
  actually opening and the wait for Enter, which need a person at a Windows desktop; the
  fallback to the temporary folder.
- *Same bytes everywhere.* Result files are opened in binary mode, so the CSV and the report
  are identical on Linux, macOS and Windows.
- *Known limits.* `kron.exe` is not signed (Windows asks once before running it). File paths
  go through the system code page, so a path with characters outside it may not open.

**Generator outages (2026-11-16)**

- *Meaning.* The generator's P and Q leave its bus's schedule; nothing is redispatched, so the
  slack bus makes up the power. A bus whose last generator goes stops holding its voltage: PV
  becomes PQ. If that bus is the slack and no other slack bus has a generator, the first PV bus
  becomes the slack at its base-case angle. That is the rule of MATPOWER's `bustypes`.
- *How.* A second Jacobian pattern, `build_jacobian_pattern(c, Y, true)`, has an angle and a
  magnitude slot for every bus; what a solve holds fixed (a slack bus's two, a PV bus's
  magnitude) is an identity row and column. A change of bus type is then a change of which
  slots are fixed, on one pattern and one ordering. An outage that changes no type (another
  generator remains at the bus, or the bus is PQ) changes only the schedule, so the base-case
  factors are the exact Jacobian at the start and steps are taken with them; an outage that
  changes a type is solved by Newton-Raphson, refactorising in the base pivot order. The
  work-space routines (mismatch, Jacobian, update, Newton) take their pattern and schedule
  from the work space, so branch and generator outages share them.
- *Cost.* On top of the branch outages, one core: 510 generator outages of the 2,869-bus case
  in about 2.2 s (4.4 ms each); 1,445 of the 9,241-bus case add about 7.4 s on four cores.
  Slower per outage than a branch (about three refactorisations each): most generators are
  alone at their bus, so most outages change a type. The low-rank route (unfixing one slot
  changes one row and one column of the Jacobian) is not built.
- *Checked.* docs/VALIDATION_GEN.md: all 2,729 generator outages of the twelve cases have
  MATPOWER's verdict, |V| within 5.5e-11 pu. Where the reference bus loses its only generator
  (one outage per case) MATPOWER's `runpf` stops with an error, so the reference script changes
  the bus types by that rule itself before `runpf`: there MATPOWER confirms the numbers, not
  the rule. There is no second implementation: the Python engine does branch outages only.
- *Default.* Off for `kron n1` (the validation and benchmark of branch outages stay comparable),
  on for the quick way `kron CASE.m`.

