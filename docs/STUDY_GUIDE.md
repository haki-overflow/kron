# Study guide: how Kron works and how to talk about it

For the owner of the project. Read it top to bottom once, then use the questions at the end to
test yourself. Everything here is something an interviewer can ask, and every number is in the
repository where you can show it.

## 1. The problem in one minute

A power grid is buses (substations) joined by branches (lines and transformers). Generators push
power in, loads take it out. An operator must know, for the grid as it is now:

- the **voltage** at every bus (it must stay near its nominal value, say 0.95 to 1.10 per unit);
- the **power flowing** through every branch (it must stay under the branch's rating).

Finding those from the injections is the **load flow** (or power flow). It is the most-run
calculation in power engineering.

**N-1** asks: if any *one* branch trips, is the grid still fine? "Fine" means the load flow still
has a solution, no voltage leaves its band, nothing overloads, and nobody loses supply. It is a
planning and operating rule everywhere, because single failures happen all the time. To answer it
you run one load flow per branch: 16,049 of them for the 9,241-bus European test case.

That is what Kron does, and only that: every branch, and on request every generator, out in
turn, each answered exactly.

## 2. The load flow, step by step

**Per unit.** Every quantity is divided by a base value, so voltages sit near 1.0 and a
transformer's two sides can be compared. Kron uses a base of 100 MVA unless the file says
otherwise.

**The admittance matrix, Ybus.** Each branch has an impedance R + jX; its admittance is
y = 1/(R + jX). Ybus collects them: the diagonal entry of a bus is the sum of the admittances
connected to it, the off-diagonal entry between two buses is minus the admittance joining them.
With it, the currents injected at the buses are I = Ybus · V. It is **sparse**: a bus touches
three or four others, so out of 9,241 × 9,241 entries only about 41,000 are not zero.

**Three kinds of bus.**

| Kind | Known | Unknown | What it is |
|---|---|---|---|
| PQ | P, Q | \|V\|, angle | a load bus |
| PV | P, \|V\| | Q, angle | a generator holding its voltage |
| Slack | \|V\|, angle | P, Q | one generator that takes up the losses; its angle is the reference |

**The equations.** At every bus, the power the network draws must equal what is injected:
S = V · conj(I) = V · conj(Ybus · V). The difference between the two sides is the **mismatch**.
Solving the load flow means making the mismatch zero. The equations are **non-linear** (voltage
times voltage), so they cannot be solved in one go.

**Newton-Raphson.** Guess the voltages. Compute the mismatch. Ask "how would the mismatch change
if I nudged each unknown?": that table of sensitivities is the **Jacobian** J. Solve the linear
system J · Δx = mismatch, correct the guess by Δx, repeat. Near the answer the error squares at
every step (1e-2, 1e-4, 1e-8), which is why four or five steps are enough. Kron stops when the
largest mismatch is below 1e-10 per unit.

The expensive part of each step is solving J · Δx = mismatch. J is sparse too (17,036 unknowns
and 129,412 non-zeros for the 9,241-bus case).

**More than one solution.** The equations can have a second, physically wrong solution with very
low voltages. Which one Newton finds depends on where it starts. Kron found a live example: one
outage of the 2,383-bus case, where MATPOWER started from the voltages stored in the file lands
on a solution with 0.38 pu, and started from the solved base case gives 0.89 pu, the real one.

## 3. What makes N-1 expensive, and what Kron does about it

Done naively, N-1 is 16,049 separate load flows, each with four or five Jacobian solves. Each
solve needs an **LU factorisation**: J is split into a lower and an upper triangular matrix,
L · U, after which solving is two cheap triangular sweeps. Factorising is the costly part,
several times a solve.

Kron's ideas, in order of how much they save:

1. **Start from the base case.** After one branch trips, most of the grid barely changes. So
   each outage starts from the solved base case, not from scratch.

2. **One pattern for everything.** Removing a branch does not change *where* the non-zeros of
   Ybus and J are, only four values. So the pattern, and the order in which the unknowns are
   eliminated (the **fill-reducing ordering**, which keeps L and U sparse), is found once per case
   and reused for every outage.

3. **Reuse the base case's factors (the main trick).** An outage changes J only in the rows and
   columns of the branch's two ends: at most four unknowns out of thousands. Mathematically the
   new matrix is the old one plus a **low-rank correction**, and the **Woodbury formula** says
   how to solve with the new matrix using only the factors of the old one plus a tiny 4 × 4
   system. So Kron factorises once, for the base case, and solves most outages without ever
   factorising again: about 97 % of them on the realistic grids. When that converges too slowly
   it switches to new factors, and as a last resort starts flat.

4. **The first step is free.** At the base solution the mismatch is zero everywhere except at the
   two ends of the lost branch, so the first correction is a combination of columns already
   computed for the Woodbury formula. No solve at all.

5. **Outages that split the grid.** If a branch is the only link to part of the grid (a
   **bridge**), tripping it leaves an island with no source. Kron finds all bridges once with a
   graph algorithm (Tarjan's), and for such an outage solves the part still supplied and reports
   the buses and load lost. lightsim2grid returns nothing for these: 1,675 of 16,049 on the
   largest case.

6. **Outages with no solution** are real and are reported: the grid cannot carry that loading
   with the branch out. MATPOWER finds none either for all 34 of them.

7. **Several cores.** Outages do not depend on each other, so each core takes its share. The
   answers are identical for any number of threads.

8. **Giving up at the right time.** A Newton run that is converging improves at nearly every
   step. One that has not improved for 8 steps is wandering, and is stopped.

The exactness never depends on these tricks: every outage is accepted only when the *full* AC
mismatch is below the tolerance. The tricks change the path, not the destination.

## 4. The software side

**Why C++.** The Python engine spends its time in library calls and interpreter overhead. C++
gives control over memory and loops: no allocation inside the per-outage loop, everything in
flat arrays.

**Sparse storage.** A sparse matrix is stored as three arrays: the values, their row (or column)
numbers, and where each column (or row) starts. "Compressed sparse row" for Ybus (the mismatch
walks rows), "compressed sparse column" for the Jacobian (the factoriser wants columns).

**KLU.** The factorisation is done by KLU, a library written for circuit and power-grid
matrices, which are extremely sparse. Kron uses it for the ordering and the factorisation, then
copies L and U out and does the triangular solves itself, four right-hand sides side by side.
Measured 12 to 15 % faster per outage than KLU's own solve.

**Threads.** Each thread has its own workspace (its copy of the changing values, its factors, its
vectors). Shared data is read-only. Results are written to a slot per outage, so the output does
not depend on which thread did what.

**A compiler detail worth knowing.** C++ complex multiplication by default checks for infinities
on every product, which made it a slow library call. One flag (`-fcx-limited-range`) turns that
off. Lesson: measure before guessing; the profile showed where the time went.

**Where the time goes now** (2,869 buses, measured by instruction count): about half in the
triangular solves, about 40 % in Kron's own loops (mismatch, vector updates, results).

## 5. How we know it is right

Three independent layers, each in the repository:

1. **Against MATPOWER itself.** MATPOWER 8.0 solved every branch outage of twelve of its own
   cases, 26,349 outages. Kron's C++ engine gives the **same verdict for every one** (solved,
   solved with the same buses cut off, or no solution) and voltages within 1.4e-10 per unit
   (docs/VALIDATION_CPP.md). The answers for the cases up to 300 buses are stored and re-checked
   on every push.
2. **Against a second implementation.** The Python engine (`n1.py`) was written first and
   validated the same way; the C++ results table is tested against it.
3. **Against itself.** Three ways of solving an outage (base factors only, base factors for the
   first step, new factors throughout) must give the same voltages; so must 1, 2 and 4 threads,
   bit for bit.

Generator outages are checked the same way: 2,729 of them, same verdicts, voltages within
5.5e-11 per unit (docs/VALIDATION_GEN.md).

What is *not* validated: generator reactive-power limits inside N-1 (the C++ engine does not
model them), anything dynamic.

## 6. How we know it is fast

`bench/run.py` gives pandapower, lightsim2grid and Kron the same network and times a full N-1.
The numbers are in docs/BENCHMARK.md. Things to say plainly:

- lightsim2grid is the serious competitor (C++, same KLU). Kron is about twice as fast per
  outage on the large cases and answers every outage; on the 300-bus case the two are level,
  because 19 outages with no solution are retried from a flat start before Kron gives up.
- The measurements are from a shared 4-core cloud machine and move by 10 to 20 % between runs.
- The comparison is one core against one core; the multi-core time is Kron's alone.

## 7. Questions to expect, with answers

**What does your project do?**
It runs an exact AC N-1 contingency analysis: every line and transformer out in turn, a full
load flow for each. It is validated outage by outage against MATPOWER and benchmarked against
pandapower and lightsim2grid.

**Why N-1 and not something bigger?**
I had a tool with ten shallow studies. None was validated properly. I chose the one study where I
could prove correctness against a reference and measure speed against real alternatives.

**What is the Jacobian?**
The matrix of how each power mismatch changes with each unknown voltage angle and magnitude.
Newton's method solves a linear system with it at every step.

**Why is Newton-Raphson fast? When does it fail?**
Near the solution the error squares each step. It fails when the start is far from the solution,
when there is no solution (the grid is loaded past what it can carry), or it can land on a
second, low-voltage solution. I have a concrete example of the last one from the 2,383-bus case.

**How do you avoid refactorising for every outage?**
An outage changes the Jacobian in the rows and columns of two buses only. That is a low-rank
change, and the Woodbury identity lets me solve with the changed matrix using the base case's
factors plus a small dense system of at most 16 unknowns. About 97 % of outages never need a new
factorisation.

**Is that still exact?**
Yes. It is an iteration that stops only when the full non-linear mismatch is below 1e-10. Using
an approximate Jacobian changes how many steps it takes, not what it converges to.

**What happens when a line outage splits the grid?**
I find the bridges of the graph once. For a bridge outage, the buses with no path to a slack bus
are held out of the equations, the rest is solved, and the lost load is reported.

**How did you validate it?**
Against MATPOWER 8.0 on all 26,349 outages of twelve cases: identical verdicts, voltages within
1.4e-10 per unit. Plus a second implementation in Python and consistency tests.

**Why did pandapower and lightsim2grid not agree with you exactly on the small cases?**
Their copies of those cases differ slightly from MATPOWER's file: pandapower adds a small branch
conductance, and lightsim2grid drops the charging of four branches when it reads pandapower's
network. I traced both. On the large cases they agree with Kron to 1e-8 or better.

**How does it scale with threads?**
Close to linearly: 3.9 times faster on 4 cores for the largest case, because outages are
independent and each thread has its own workspace.

**What happens when a generator trips?**
Its power is gone and the slack bus makes it up (no redispatch). If it was the last generator
at its bus, that bus can no longer hold its voltage, so it changes from PV to PQ and gains an
unknown. I solve those on a Jacobian with a slot for every bus, where anything held fixed is an
identity row, so the bus type can change without rebuilding the matrix structure. If the slack
bus loses its only generator, the first PV bus becomes the slack: that is MATPOWER's documented
rule, although MATPOWER's own solver crashes in that case, which I found while validating.

**What would you do next?**
Generator reactive limits inside N-1, redispatch after a generator outage, N-2 with screening, and a study of
whether a GPU helps (sparse triangular solves are hard to speed up on a GPU, so I would measure
before promising anything).

**Where is it slow or weak?**
Outages without a solution are the expensive ones: it tries from the base case, then from a
flat start. I cut that cost by stopping a run that has made no progress for 8 steps, after
looking at the traces of every such outage, and re-checked every verdict against MATPOWER. The
triangular solves are memory-bound and are now half the time. It reads only MATPOWER files.

**What does an engineer see?**
A summary in the terminal, a CSV with one row per outage, and with `--report` a page for the
browser: how many outages are fine, add a violation, split the grid or have no solution; the
worst ones ranked; and a table to search. It counts only *new* violations, the ones the base
case does not already have, because a grid that starts with one low bus would otherwise make
every outage look bad.

**You used AI to write it. What did you do?**
I chose the problem, the scope and the trade-offs, and I insisted on evidence: every claim has a
script that reproduces it. The AI wrote the code. I can explain what each part does and why it is
there, and the validation does not depend on trusting either of us.

## 8. Words to know

| Word | Meaning |
|---|---|
| Bus | A node of the grid (a substation busbar) |
| Branch | A line or transformer between two buses |
| Per unit (pu) | A quantity divided by its base value |
| Ybus | The admittance matrix: currents = Ybus × voltages |
| Mismatch | Injected power minus the power the network draws at a bus |
| Jacobian | Sensitivities of the mismatches to the unknowns |
| LU factorisation | Splitting a matrix into lower × upper triangular, so solving is cheap |
| Fill-in | Zeros that become non-zeros during factorisation; a good ordering keeps it small |
| Low-rank update | A change to a matrix that touches only a few rows and columns |
| Woodbury formula | Solves with a low-rank-updated matrix using the old factors |
| Bridge | A branch whose removal disconnects the graph |
| Slack bus | The reference bus that balances the losses |
| Contingency | An outage that is studied |
