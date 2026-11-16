// Unit tests of the engine's pieces. Run: kron_tests <folder with the MATPOWER test cases>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "kron/engine.hpp"
#include "kron/lu.hpp"

using namespace kron;

static int failures = 0, checks = 0;
#define CHECK(cond)                                                              \
  do {                                                                           \
    ++checks;                                                                    \
    if (!(cond)) {                                                               \
      ++failures;                                                                \
      std::printf("FAILED %s:%d  %s\n", __FILE__, __LINE__, #cond);              \
    }                                                                            \
  } while (0)

static const char* kTiny = R"(function mpc = tiny
% a slack bus, a ring of three buses, and a spur: 1-2, 2-3, 3-1 (twice), 3-4, 4-5; bus 6 isolated
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
  10 3 0   0  0 0  1 1.02 0 135 1 1.1 0.9;
  20 2 20  5  0 0  1 1    0 135 1 1.1 0.9;
  30 1 40  10 0 5  1 1    0 135 1 1.1 0.9;
  40 1 15  5  0 0  1 1    0 135 1 1.1 0.9;
  50 1 10  2  0 0  1 1    0 135 1 1.1 0.9;
  60 4 0   0  0 0  1 1    0 135 1 1.1 0.9;
];
mpc.gen = [
  10 0  0 99 -99 1.03 100 1 200 0;
  20 30 0 50 -50 1.01 100 1 100 0;
  20 10 0 50 -50 1.05 100 0 100 0;
];
mpc.branch = [
  10 20 0.01 0.05 0.02 100 0 0 0    0 1 -360 360;
  20 30 0.02 0.08 0.02 100 0 0 0    0 1 -360 360;
  30 10 0.02 0.08 0.02 100 0 0 0.98 0 1 -360 360;
  30 10 0.02 0.08 0.02 100 0 0 0    0 1 -360 360;
  30 40 0.03 0.10 0.01 100 0 0 0    0 1 -360 360;
  40 50 0.03 0.10 0.01 100 0 0 0    0 1 -360 360;
  50 60 0.03 0.10 0.01 100 0 0 0    0 1 -360 360;
];
)";

static void test_reader() {
  Case c = read_matpower(kTiny);
  CHECK(c.name == "tiny" && c.base_mva == 100.0);
  CHECK(c.n_bus == 5 && c.n_branch == 6);                // bus 60 and its branch are left out
  CHECK(c.notes.size() == 2);
  CHECK(c.type[0] == BusType::Slack && c.type[1] == BusType::PV && c.type[2] == BusType::PQ);
  CHECK(c.vset[0] == 1.03 && c.vset[1] == 1.01);         // the first generator in service
  CHECK(std::fabs(c.pg[1] - 0.30) < 1e-15);              // the generator out of service is not counted
  CHECK(std::fabs(c.pd[2] - 0.40) < 1e-15 && std::fabs(c.bs[2] - 0.05) < 1e-15);
  CHECK(c.from[2] == 2 && c.to[2] == 0 && c.tap[2] == 0.98 && c.tap[3] == 1.0);
  CHECK(c.file_row[5] == 6);
  bool threw = false;
  try { read_matpower("hello"); } catch (const std::exception&) { threw = true; }
  CHECK(threw);
}

static void test_ybus_and_bridges() {
  Case c = read_matpower(kTiny);
  Ybus Y = build_ybus(c);
  CHECK(Y.n == 5 && Y.ptr[5] == 5 + 2 * 5);              // 5 diagonals, 5 distinct bus pairs
  // each row of Ybus sums to the shunts at that bus when no tap is off-nominal: check bus 5
  cplx row(0, 0);
  for (int e = Y.ptr[4]; e < Y.ptr[5]; ++e) row += Y.val[e];
  CHECK(std::abs(row - cplx(0.0, 0.01 / 2)) < 1e-12);    // only the line charging of 4-5 is left
  CutSets S = find_cut_sets(c);
  CHECK(S.size(0) == 0 && S.size(1) == 0 && S.size(2) == 0 && S.size(3) == 0);   // the ring
  CHECK(S.size(4) == 2 && S.begin(4)[0] == 3 && S.begin(4)[1] == 4);             // 3-4 cuts 4 and 5
  CHECK(S.size(5) == 1 && S.begin(5)[0] == 4);                                   // 4-5 cuts 5
}

static void test_dense_solve() {
  std::vector<double> A = {0, 2, 1, 1, 1, 0, 2, 0, 3}, B = {7, 3, 11};          // x = (1, 2, 3)
  CHECK(dense_solve(3, A, B, 1));
  CHECK(std::fabs(B[0] - 1) < 1e-12 && std::fabs(B[1] - 2) < 1e-12 && std::fabs(B[2] - 3) < 1e-12);
  std::vector<double> S = {1, 2, 2, 4}, R = {1, 1};
  CHECK(!dense_solve(2, S, R, 1));
}

// Every way of solving an outage must land on the same voltages: with the base-case factors
// only, with the first step from them, and with new factors throughout.
static void test_strategies_agree(const std::string& file) {
  Case c = read_matpower_file(file);
  std::vector<std::vector<double>> vm(3);
  std::vector<N1Result> res;
  int steps[3] = {12, 1, 0};
  for (int s = 0; s < 3; ++s) {
    Options o;
    o.base_steps = steps[s];
    o.keep_voltages = true;
    o.threads = s == 0 ? 3 : 1;
    Engine e(c, o);
    CHECK(e.base().ok);
    res.push_back(e.run());
  }
  CHECK(res[0].outages.size() == res[1].outages.size());
  double worst = 0;
  for (size_t q = 0; q < res[0].outages.size(); ++q)
    for (int s = 1; s < 3; ++s) {
      CHECK(res[0].outages[q].status == res[s].outages[q].status);
      CHECK(res[0].outages[q].n_cut == res[s].outages[q].n_cut);
    }
  for (size_t i = 0; i < res[0].vm.size(); ++i)
    for (int s = 1; s < 3; ++s) {
      double a = res[0].vm[i], b = res[s].vm[i];
      CHECK(std::isnan(a) == std::isnan(b));
      if (!std::isnan(a)) worst = std::max(worst, std::fabs(a - b));
    }
  CHECK(worst < 1e-9);
  std::printf("  %s: %zu outages, the three strategies within %.1e pu\n", c.name.c_str(),
              res[0].outages.size(), worst);
}

static void test_tiny_n1() {
  Case c = read_matpower(kTiny);
  Options o;
  o.keep_voltages = true;
  Engine e(c, o);
  N1Result r = e.run();
  CHECK(r.outages.size() == 6);
  CHECK(r.outages[0].status == Status::Solved);
  CHECK(r.outages[4].status == Status::Islanded && r.outages[4].n_cut == 2);
  CHECK(std::fabs(r.outages[4].lost_load_mw - 25.0) < 1e-9);
  CHECK(std::isnan(r.vm[4 * 5 + 3]) && std::isnan(r.vm[4 * 5 + 4]) && !std::isnan(r.vm[4 * 5 + 2]));
  // a single outage solved on its own gives the same answer as the run
  std::vector<double> v;
  Outage one = e.outage(5, &v);
  CHECK(one.status == Status::Islanded && one.n_cut == 1);
  for (int i = 0; i < 4; ++i) CHECK(v[i] == r.vm[5 * 5 + i]);
}

// Generator outages on the tiny case: one generator in service at the slack bus 10 and one at
// the PV bus 20.
static void test_generator_outages() {
  Case c = read_matpower(kTiny);
  CHECK(c.n_gen == 2 && c.gen_bus[0] == 0 && c.gen_bus[1] == 1 && c.gen_file_row[1] == 2);
  Options o;
  o.generators = true;
  o.keep_voltages = true;
  Engine e(c, o);
  N1Result r = e.run();
  CHECK(r.outages.size() == 6 && r.gen_outages.size() == 2);
  const double* slack_out = r.gen_vm.data();          // the slack loses its generator
  const double* pv_out = r.gen_vm.data() + 5;         // bus 20 loses its generator
  CHECK(r.gen_outages[0].status == Status::Solved && r.gen_outages[1].status == Status::Solved);
  // bus 20 takes over as slack and holds 1.01; bus 10 is a PQ bus now and no longer at 1.03
  CHECK(std::fabs(slack_out[1] - 1.01) < 1e-12 && std::fabs(slack_out[0] - 1.03) > 1e-4);
  // bus 20 without its generator is a PQ bus: no longer at 1.01; the slack still holds 1.03
  CHECK(std::fabs(pv_out[0] - 1.03) < 1e-12 && std::fabs(pv_out[1] - 1.01) > 1e-4);
  std::vector<double> v;
  Outage one = e.gen_outage(1, &v);
  CHECK(one.status == Status::Solved && one.gen == 1 && one.branch == -1);
  for (int i = 0; i < 5; ++i) CHECK(v[i] == pv_out[i]);
  // branch outages are the same with or without generator outages
  Options plain;
  plain.keep_voltages = true;
  N1Result b = Engine(c, plain).run();
  CHECK(b.vm.size() == r.vm.size());
  for (size_t i = 0; i < b.vm.size(); ++i) CHECK((std::isnan(b.vm[i]) && std::isnan(r.vm[i])) || b.vm[i] == r.vm[i]);
}

int main(int argc, char** argv) {
  test_reader();
  test_generator_outages();
  test_ybus_and_bridges();
  test_dense_solve();
  test_tiny_n1();
  if (argc > 1) {
    std::string dir = argv[1];
    for (const char* name : {"case9", "case14", "case30", "case57", "case118", "case300"})
      test_strategies_agree(dir + "/" + name + ".m");
  }
  std::printf("%d checks, %d failed\n", checks, failures);
  return failures ? 1 : 0;
}
