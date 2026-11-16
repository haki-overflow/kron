# Roadmap: what is left, in order

Written 2026-11-16 after a whole-codebase audit, for the owner. Kron is finished as a project
you can show: the engine is validated, benchmarked, tested on three systems and documented.
Nothing below is needed before you show it. It is what would make it better, sorted by who can
do it and how hard it is.

How to use this file with an AI assistant: start a session in this repository and paste one
task's text. Every task names its gate, the check that says it is done. Tell the assistant to
read AGENTS.md and NOTES.md first; they hold the rules and everything learned so far.

## A. Only you can do these (no AI needed, about 30 minutes in all)

| # | Task | Why |
|---|---|---|
| A1 | Make the `kron` repository public (Settings, bottom of the page, "Change visibility") | Nobody else can see it today |
| A2 | Publish release `v0.1.0` (Releases, "Draft a new release", new tag `v0.1.0`, Publish). Two minutes later check that `kron-windows-x64.zip` is attached | The README's Windows download link is dead until this exists. The automatic build of the zip on a release has never run |
| A3 | On a Windows PC: download the zip, drag `example-case118.m` onto `kron.exe`. Does the report open in the browser? Does the black window wait for Enter? | These two things could not be tested without a Windows desktop |
| A4 | Read docs/STUDY_GUIDE.md and answer its 16 questions aloud without looking | The project is only as strong as your explanation of it |
| A5 | Add a one-line description and topics on the repository page (`power-systems`, `contingency-analysis`, `load-flow`, `cpp`) | It is what people see first in a search |
| A6 | Delete `GridLens_v1` when you are comfortable; `gridlens-workspace` holds the same history | Tidiness |

If A3 fails, tell an assistant exactly what you saw; the code is `open_in_browser` and
`wait_if_own_console` in cpp/app/kron.cpp.

## B. Small tasks, safe for any model (each under an hour)

Each is self-contained and guarded by the existing tests: if `python -m pytest -q` and
`ctest --test-dir build` still pass, and the task's own gate is met, it is done.

**B1. Sort and name the columns of the CSV for a spreadsheet.**
Add the branch name ("12-15 (2)") as a column of `kron n1 --out`. Gate: a new assertion in
tests/test_cpp.py; the Python wrapper's docstring lists the column.

**B2. `kron pf --out FILE.csv`.**
The one-load-flow command prints every bus to the screen; let it write a CSV instead and print
only the summary. Gate: a test comparing the file with MATPOWER's stored base case
(tests/data/n1_matpower/*.npz, row 0) to 1e-8 pu.

**B3. The report: download the table as CSV, and remember the filter in the page address.**
In cpp/app/report.html. Gate: render it in a headless browser in light, dark and phone width
and look at it, as AGENTS.md says; no console errors.

**B4. A second example case in the Windows zip** (case300, which has every kind of outcome).
In tools/build_windows.sh. Gate: the zip lists it; README.txt mentions it.

**B5. Unicode file paths on Windows.**
`kron.exe` opens files through the system code page. Use `wmain` and `_wfopen` on Windows.
Gate: a test in the `windows-test` job of .github/workflows/tests.yml that runs a case from a
folder with a non-ASCII name.

**B6. A `CITATION.cff` and a `CONTRIBUTING.md`** (how to build, test and validate; taken from
AGENTS.md). Gate: GitHub shows "Cite this repository".

## C. Medium tasks (half a day each; a careful model, and read NOTES.md first)

**C1. Generator outages. DONE 2026-11-16** (`kron n1 --generators`, docs/VALIDATION_GEN.md).
What was asked: take each generator out in turn as well as each branch. A bus that loses its last generator
stops holding its voltage (PV becomes PQ), which changes which unknowns exist, so the low-rank
trick needs the new unknown's row and column. Simplest correct way first: new factors for these
outages (`--base-steps 0` path), optimise later. Gate: MATPOWER (tools/matpower_n1.m extended
to switch generators off) gives the same verdict and |V| within 1e-8 pu on all twelve cases.

**C2. Generator reactive-power limits in the C++ engine.**
The Python engine has them (solver.solve_with_qlimits, n1.Grid with qlim=True). Port the same
rule: a PV bus whose Q leaves its limits becomes PQ at the limit, and goes back when its voltage
passes the set-point. Gate: agreement with MATPOWER's `pf.enforce_q_lims` on all twelve cases;
where they differ, find out why before changing anything (MATPOWER's rule switches one bus at
a time by default).

**C3. Ready-made programs for Linux and macOS in the release.**
Extend .github/workflows/release.yml: build with `-DKRON_KLU_SOURCE` and `-DKRON_STATIC=ON`
on Linux, without `-static` on macOS (it does not allow it; link KLU statically only). Gate:
both run `kron n1 tests/data/case118.m` on a clean GitHub runner.

**C4. `pip install kron-n1`.**
A wheel that carries the program (scikit-build-core or cibuildwheel), so `kron.py` needs no
separate build. Gate: in a fresh virtual environment, `pip install` then
`python -c "import kron; print(len(kron.n1('tests/data/case118.m')))"` prints 186.

**C5. A single-line diagram in the report.**
Draw the grid (force layout of the buses) and colour the branches by what their outage does.
Only worth it up to about 300 buses; above that a diagram is a hairball. Gate: looked at in a
browser on case118 and case300; hidden above 500 buses.

## D. Hard tasks (days; use the strongest model you have, and expect some to fail)

**D1. Fewer Newton steps per outage.**
About 6.2 steps are taken per outage with the base-case factors, converging linearly. A
quasi-Newton (Broyden) update on top of them should need 3 to 4. Gate: every verdict still
matches MATPOWER; `bench/run.py --large` shows at least 20 % less time per outage, measured by
alternating runs (the machine's noise is 10 to 20 %).

**D2. Solves that use the sparsity of the right-hand side.**
The triangular solves are half the time. The columns of Z (docs/DESIGN.md section 7) come from
unit vectors; only part of L is reached. Gate as D1.

**D3. N-2 with screening.**
Two branches out at once is millions of cases. Screen with a linear (DC) estimate, solve
exactly only the dangerous pairs. Gate: on case118 every pair is also solved exactly, and the
screen misses none that has a violation.

**D4. GPU.**
Do not start with code. Start with a one-page note: which step would move to the GPU, what the
profile says it costs now, and what published work reports. Sparse triangular solves are hard
to speed up on a GPU; batching many outages' dense small systems is not where the time is.
Gate: a written go or no-go in docs/, with numbers.

## E. Not worth doing

- **Rewriting the Python engine or removing it.** It is the second implementation the C++ is
  tested against. Leave it.
- **More study types** (short circuit, harmonics, dynamics). That is how the first project
  became wide and shallow.
- **A desktop window for Kron.** The report page in the browser does the same job on every
  system with no extra dependency.
- **Chasing the last 10 % against lightsim2grid by tuning.** The remaining gains are D1 and D2,
  which are real work, not tuning.

## If you have one more session with a strong model today

In this order: A1 to A3 yourself (they unblock everyone else), then C2 (generator reactive
limits: the largest remaining gap in the model, and its gate is the existing MATPOWER
harness), then B5. C1 is done.
Everything in B can wait for any model.
