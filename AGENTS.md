# Kron: an exact, validated, fast N-1 contingency engine

Read NOTES.md first when picking up the work: where things stand and what is next.

## Where the project stands (2026-11-11)
The owner is an electrical engineering student who does not code; the project is AI-built and
stays that way. Goal: one real problem (AC N-1 contingency analysis) solved exactly, validated
against reference tools, and fast; proof of depth for employers (performance, correctness, clean
engineering), runnable and checkable by a reviewer in 5 minutes.

Kron started (2026-11-11) from the load flow and N-1 of GridLens, the owner's browser grid
simulator (`haki-overflow/gridlens-workspace`, a separate side project). Kron is the main project.
The name: Kron reduction, the classic network-reduction method.

## Plan (agreed with the owner)
1. Done: the Python engine (load flow, N-1, readers, tests) brought over on its own.
2. Done: a one-command benchmark against pandapower and lightsim2grid (`bench/run.py`),
   published with the numbers where Kron loses.
3. Done: every outage of twelve MATPOWER cases (up to 9,241 buses) checked against MATPOWER
   itself: the same verdict everywhere, |V| within 1.3e-7 pu (7e-10 at a tighter tolerance).
   docs/VALIDATION_N1.md; the cases up to 300 buses run in the tests.
4. Next: C++ engine and command-line program, built to docs/DESIGN.md (milestones M0 to M5,
   each with a measured gate). No Python is needed to run it. Python stays for the
   validation and benchmark scripts and, late, a thin optional wrapper. The Python engine here
   stays in the tests as an independent second implementation until the C++ one is validated.
5. Multi-core across outages, generator outages, report only new violations. Then an honest GPU
   attempt with a written go / no-go.
6. README, 5-minute demo, short technical report. A study guide for the owner is written with
   each phase (power-system side and software side): what was built, why, interview questions.

Measured numbers: docs/BENCHMARK.md (made by `python bench/run.py --large --write`).

## Rules
- Do not change solver maths unless asked. After a refactor, show old and new outputs match.
- No performance or accuracy claim in the README without a script in the repo that reproduces it.
- Say plainly what is not validated.
- Dependencies: numpy, scipy, pandas, pytest. Ask before adding one.
- Commits: authored and committed as the owner, with no Claude attribution lines in the message
  (owner's instruction). In a fresh clone set `git config --local user.name` / `user.email` to
  the owner's GitHub identity before committing; ask the owner for it if it is not set.
- Keep NOTES.md current: update it at the end of each step and before a long session's memory
  is compacted (where the work stands, what was learned, what is next).
- Write for a reader who is not a programmer: plain words in the README, docs and messages.

## Layout
```
solver.py    ybus_sparse, newton_raphson (sparse, analytical Jacobian), dc_loadflow,
             solve_with_qlimits (PV -> PQ switching); fast_decoupled and gauss_seidel
             (dense, small cases) kept as cross-checks
studies.py   contingency (N-1, the plain definition), outage, solve_supplied, overloads
n1.py        fast exact N-1: Grid (set up once per case), Jacobian (one pattern and ordering
             for every outage), first_step (Woodbury), cut_sets (bridges)
gridcore.py  prep_case (validation, islands), loadflow (fallback chain, failure_hint),
             solve_case (on a model.Case), CASES (small examples)
model.py     element model: Case with bus / branch / gen / load / shunt tables
formats.py   readers: MATPOWER .m, IEEE CDF, CSV
bench/       run.py: the benchmark against pandapower and lightsim2grid (its own requirements.txt);
             prototype_no_refactor.py: the experiment behind docs/DESIGN.md section 3
tools/       matpower_n1.m / .sh (MATPOWER in Octave on every outage), validate_n1.py (Kron
             against it, writes docs/VALIDATION_N1.md); reference_pf.py (makes tests/data/reference_pf.json with PYPOWER),
             validation_report.py (writes docs/VALIDATION.md)
tests/       python -m pytest -q
```

## Data model
- All quantities per unit. Bus table: `Type` (Slack / PV / PQ), `V`, `Pg`, `Qg`, `Pd`, `Qd`,
  `Bs`; optional `Gs`, `Va` (deg), `Qmin`, `Qmax`, `kV`, `Num`, `Name`.
- Line table: `From`, `To` (1-based bus rows), `R`, `X`, `B` (total charging), `Tap`; optional
  `Shift` (deg), `Rate` (MVA, 0 = none), `InService`. Branch model as MATPOWER: the From half
  of the charging sits behind the tap, Yff = (y + jB/2)/a².
- `solve_loadflow(bus, lines, method, tol, init, damp, max_iter)` -> `(res, flows, ok, hist)`.
