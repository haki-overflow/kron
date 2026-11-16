// The load flow and the N-1 contingency engine.
//
// N-1: every branch in service (and, on request, every generator) is taken out in turn and the
// AC load flow is solved again on the full equations. A generator outage: its power is gone and
// the slack bus makes it up; a bus that loses its last generator stops holding its voltage
// (PV becomes PQ); if the slack bus loses its last generator the first PV bus becomes the
// slack, as in MATPOWER. An outage that cuts buses off from every slack bus is answered for the
// part still supplied; an outage with no solution is reported as such.
#pragma once
#include <memory>
#include <string>
#include <vector>

#include "kron/case.hpp"
#include "kron/network.hpp"

namespace kron {

struct Options {
  double tol = 1e-10;      // stop when the largest power mismatch is below this (pu)
  int max_iter = 30;       // Newton steps from a flat start
  int patience = 8;        // give a Newton run up when its best mismatch has not improved by
                           // a tenth in this many steps (it is wandering, not converging)
  int warm_iter = 10;      // Newton steps from the base case with new factors
  int base_steps = 12;     // steps taken with the base-case factors before new ones are made
                           // (0: never use them; 1: only the first step)
  int low_rank = 16;       // the base factors are used when an outage changes at most this
                           // many unknowns' rows and columns of the Jacobian
  int threads = 1;
  bool generators = false; // also take every generator out in turn
  double vmin = 0.95, vmax = 1.10;   // voltage limits for the count of violations (pu)
  bool keep_voltages = false;        // keep |V| of every bus for every outage
};

enum class Status { Solved, Islanded, NoSolution };

struct LoadFlow {
  bool ok = false;
  int iterations = 0;
  std::vector<double> vm, va_deg;    // per bus
  double loss_mw = 0.0;
  double min_v = 0.0;
  int min_v_bus = -1;                // bus row
  int violations = 0, overloads = 0;
};

struct Outage {
  int branch = -1;                   // branch row, or -1 for a generator outage
  int gen = -1;                      // generator row (Case::gen_*), or -1 for a branch outage
  Status status = Status::NoSolution;
  int violations = 0;                // buses still supplied outside [vmin, vmax]
  int new_violations = 0;            // of those, buses that are inside the limits in the base case
  double min_v = 0.0;
  int min_v_bus = -1;
  double loss_mw = 0.0;
  int overloads = 0;                 // branches above their rating
  int new_overloads = 0;             // of those, branches within their rating in the base case
  double lost_load_mw = 0.0;         // load of the buses cut off
  int n_cut = 0;                     // buses cut off
  int steps = 0;                     // Newton steps taken
  int factorizations = 0;            // new factorisations made
  bool flat_start = false;           // solved (or not) from a flat start after the warm start failed
};

struct N1Result {
  std::vector<Outage> outages;       // one per branch in service, in branch order
  std::vector<double> vm;            // with keep_voltages: outages.size() x n_bus, NaN where a
                                     // bus is cut off or the outage has no solution
  std::vector<Outage> gen_outages;   // with Options::generators: one per generator in service
  std::vector<double> gen_vm;        // with keep_voltages: gen_outages.size() x n_bus
  double setup_seconds = 0.0, run_seconds = 0.0;
  int threads = 1;                   // threads that did the work
};

class Engine {
 public:
  // Checks the case, builds the matrices and solves the base case (from a flat start).
  // The engine keeps its own copy of the case.
  // Throws std::runtime_error, in plain words, when the case cannot be solved as given.
  Engine(const Case& c, const Options& opt);
  ~Engine();

  const LoadFlow& base() const;
  N1Result run() const;
  // One outage of branch row k (in service), solved on the calling thread.
  Outage outage(int k, std::vector<double>* vm = nullptr) const;
  // One outage of generator row g, solved on the calling thread.
  Outage gen_outage(int g, std::vector<double>* vm = nullptr) const;
  const CutSets& cut_sets() const;
  int unknowns() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> p_;
};

const char* status_name(Status s);

}  // namespace kron
