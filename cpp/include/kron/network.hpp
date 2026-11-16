// The network's matrices in fixed sparsity patterns, built once per case:
// the admittance matrix (Ybus), the load-flow Jacobian, and the bridges of the graph.
#pragma once
#include <array>
#include <complex>
#include <vector>

#include "kron/case.hpp"

namespace kron {

using cplx = std::complex<double>;

// Ybus in compressed sparse rows, every diagonal entry stored.
struct Ybus {
  int n = 0;
  std::vector<int> ptr, idx;            // row i holds entries ptr[i] .. ptr[i+1]-1, columns idx[]
  std::vector<cplx> val;
  std::vector<int> diag;                // position of (i, i)
  // per branch row: its four admittances (Yff, Ytt, Yft, Ytf) and where they sit in val
  // (at (f,f), (t,t), (f,t), (t,f)); taking the branch out is four subtractions.
  std::vector<std::array<cplx, 4>> y4;
  std::vector<std::array<int, 4>> pos;  // -1 for a branch out of service
};

// The four admittances of branch k: series y = 1/(R + jX), charging jB/2 at each end, tap a
// and phase shift at the From side (t = a e^{j shift}); the From half of the charging sits
// behind the tap, Yff = (y + jB/2)/a^2, as in MATPOWER.
std::array<cplx, 4> branch_admittances(const Case& c, int k);

Ybus build_ybus(const Case& c);

// The unknowns ("slots") of the load flow and the Jacobian's pattern.
// Every non-slack bus has an angle slot; every PQ bus has a magnitude slot.
// J = [[dP/dθ, dP/d|V|], [dQ/dθ, dQ/d|V|]] in compressed sparse columns.
struct JacPattern {
  int N = 0, na = 0;                    // unknowns; angle slots come first (0 .. na-1)
  std::vector<int> pa, pm;              // per bus: its angle / magnitude slot, -1 if none
  std::vector<int> ang, mag;            // per angle / magnitude slot (from 0): its bus
  std::vector<int> Ap, Ai;              // CSC pattern, rows sorted within a column
  std::vector<int> col_of;              // per stored entry: its column
  // per Ybus entry (i, k): where its four contributions go in the values array, -1 if the
  // slot does not exist: [Re dS/dθ at (pa i, pa k), Re dS/d|V| at (pa i, pm k),
  //                       Im dS/dθ at (pm i, pa k), Im dS/d|V| at (pm i, pm k)]
  std::vector<std::array<int, 4>> map;
  std::vector<int> diag;                // per slot: position of its diagonal entry
  std::vector<int> rptr, rpos;          // per slot (row): the positions of its entries
};

// every_bus: an angle and a magnitude slot for every bus, whatever its type. A slot that a
// solve holds fixed (a slack bus's two, a PV bus's magnitude) is then an identity row and
// column, and a bus can change type from one solve to the next on the same pattern.
JacPattern build_jacobian_pattern(const Case& c, const Ybus& Y, bool every_bus = false);

// For every branch whose outage cuts buses off from every slack bus (a bridge with no slack
// on its far side): those buses, ascending. cut_ptr has n_branch + 1 entries.
struct CutSets {
  std::vector<int> ptr, bus;
  int size(int k) const { return ptr[k + 1] - ptr[k]; }
  const int* begin(int k) const { return bus.data() + ptr[k]; }
  const int* end(int k) const { return bus.data() + ptr[k + 1]; }
};

CutSets find_cut_sets(const Case& c);

}  // namespace kron
