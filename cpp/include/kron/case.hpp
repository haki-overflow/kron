// A power-system case as flat arrays, and the MATPOWER reader.
//
// Everything is per unit on base_mva. Bus and branch rows are 0-based and in file order
// (buses of MATPOWER type 4, "isolated", are left out with their branches and generators).
#pragma once
#include <string>
#include <vector>

namespace kron {

enum class BusType : unsigned char { PQ = 0, PV = 1, Slack = 2 };

struct Case {
  std::string name;
  double base_mva = 100.0;
  int n_bus = 0, n_branch = 0;

  // per bus
  std::vector<int> num;          // the file's bus number
  std::vector<BusType> type;     // Slack: MATPOWER type 3; PV: a generator in service holds its voltage
  std::vector<double> vset;      // voltage set-point of a Slack / PV bus (pu); the file's Vm otherwise
  std::vector<double> va_deg;    // the file's angle; only a Slack bus's is used (its reference angle)
  std::vector<double> pg, qg;    // generation in service, summed per bus (pu)
  std::vector<double> pd, qd;    // load (pu)
  std::vector<double> gs, bs;    // bus shunt conductance and susceptance (pu at 1 pu voltage)

  // per branch
  std::vector<int> from, to;     // bus rows
  std::vector<int> file_row;     // the branch's row in the file's branch matrix, from 1
  std::vector<double> r, x, b;   // series impedance and total line charging (pu)
  std::vector<double> tap;       // off-nominal ratio at the From side (1 = none)
  std::vector<double> shift_deg; // phase shift at the From side
  std::vector<double> rate;      // MVA rating (0 = none)
  std::vector<char> on;          // in service

  // per generator in service (those out of service, or at an isolated bus, are left out)
  int n_gen = 0;
  std::vector<int> gen_bus;      // bus row
  std::vector<int> gen_file_row; // its row in the file's gen matrix, from 1
  std::vector<double> gen_p, gen_q;   // pu
  std::vector<double> gen_v;     // its voltage set-point (pu)

  std::vector<std::string> notes; // what the reader left out or changed, in plain words
};

// MATPOWER case format version 2 (mpc.baseMVA, mpc.bus, mpc.gen, mpc.branch).
// Throws std::runtime_error, in plain words, for a file that is not one.
Case read_matpower(const std::string& text, const std::string& fallback_name = "case");
Case read_matpower_file(const std::string& path);

// Throws std::runtime_error when the case cannot be solved as given: no slack bus, a bus with
// no path to a slack bus, two slack buses in one connected part, an in-service branch with
// R = X = 0.
void check(const Case& c);

}  // namespace kron
