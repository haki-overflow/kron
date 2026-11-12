# Notes: where the work stands

Kept up to date by the AI agent at the end of each step and before a long session's memory is
compacted, so that a new session (or the owner) can pick the work up from this file alone.
Read with AGENTS.md (the aim, the plan, the rules).

Last updated: 2026-11-12.

## The repositories

| Repository | What it is |
|---|---|
| `haki-overflow/kron` | The main project: this engine. Started 2026-11-11 with a clean history. |
| `haki-overflow/gridlens-workspace` | The old browser simulator (GridLens v3.6), a side project. History cleaned. |
| `haki-overflow/GridLens_v1` | The original GridLens repository, renamed. Can be deleted once the owner is happy. |

## Decisions made with the owner

- One problem, done deeply: exact AC N-1 contingency analysis, validated and fast.
- The engine will be C++ only, with a command-line program. Python stays for the validation and
  benchmark scripts and, late, a thin optional wrapper. The Python engine here stays as an
  independent second implementation until the C++ one is validated.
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
3. Validation against MATPOWER itself, every outage of twelve cases (119 tests).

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

## Step 4, the C++ engine: design written (2026-11-12), waiting for the owner

docs/DESIGN.md is the design: structure, data layout, the algorithm, threads, the command-line
program, milestones M0 to M5 with a gate each, risks. Nothing is built yet.

Measured for it:
- Profile of n1.py per outage: about one factorisation (1.34 ms at 1,354 buses, 11.5 ms at
  9,241), two solves (0.29 / 2.0 ms each) and the Woodbury first step (0.75 / 4.7 ms).
- `bench/prototype_no_refactor.py`: about 97 % of outages on the pegase cases (77 % on case300)
  converge with no new factorisation at all, in about five solves, with the same answers. In
  Python that is only 10 to 15 % faster, because solves are slow there; whether it wins in C++
  depends on the cost of a solve against a factorisation in KLU. The design builds both
  strategies and lets the benchmark choose (M2).
- This machine has g++ 13, cmake 3.28 and the KLU runtime library; the KLU headers
  (libsuitesparse-dev) are not installed yet.

Waiting for the owner on: (1) default tolerance 1e-10 instead of 1e-8, (2) KLU under LGPL as
the sparse solver, (3) go-ahead for M0.

Also promised and not written yet: the study guide for steps 1 to 3 (power-system side and
software side, with interview questions).

## Open items

- `gridlens-workspace`: its automatic test run on GitHub was failing (red X); not looked at.
- Fast Decoupled and Gauss-Seidel are still in solver.py as cross-checks; they go with the C++
  engine.
- GPU attempt: no GPU in the cloud sessions; needs a machine with one (the owner's, or a free
  Colab / Kaggle notebook).
