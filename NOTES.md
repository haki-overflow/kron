# Notes: where the work stands

Kept up to date by the AI agent at the end of each step and before a long session's memory is
compacted, so that a new session (or the owner) can pick the work up from this file alone.
Read with AGENTS.md (the aim, the plan, the rules).

Last updated: 2026-11-11.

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

## Next: step 3, validation

- Install Octave and MATPOWER; for every case, solve every branch outage with MATPOWER on its
  own `.m` file and store the voltages.
- Compare Kron outage by outage: |V| within 1e-8 pu and the same verdict (solved / splits the
  grid / no solution). Generated report `docs/VALIDATION.md`, run in CI for the small cases.
- Put the large MATPOWER cases back in the test data (case300, case1354pegase, case2383wp,
  case9241pegase).
- Add back a direct test that a generator switches from PV to PQ at its reactive limit (the old
  one used textbook data that stayed with the app).
- Look at the outages Kron has no answer for (19 on case300, 2 on case1354pegase, 10 on
  case9241pegase): does MATPOWER solve them?

## Open items

- `gridlens-workspace`: its automatic test run on GitHub was failing (red X); not looked at.
- Fast Decoupled and Gauss-Seidel are still in solver.py as cross-checks; they go with the C++
  engine.
- GPU attempt: no GPU in the cloud sessions; needs a machine with one (the owner's, or a free
  Colab / Kaggle notebook).
