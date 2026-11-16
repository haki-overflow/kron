// kron: exact AC N-1 contingency analysis on a MATPOWER case.
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <shellapi.h>
#endif

#include "kron/engine.hpp"
#include "report_template.hpp"

using namespace kron;

namespace {

const char* kUsage =
    "kron " KRON_VERSION ": exact AC N-1 contingency analysis on a MATPOWER case\n"
    "\n"
    "  kron CASE.m                the quick way (on Windows: drop the file on kron.exe): runs the\n"
    "                             N-1, writes CASE.n1.html and CASE.n1.csv beside the case and\n"
    "                             opens the report in the browser (--no-open: do not open it).\n"
    "                             Generators are taken out in turn as well as branches.\n"
    "  kron n1 CASE.m [options]   take every line and transformer out in turn and solve the\n"
    "                             AC load flow again for each\n"
    "      --generators           also take every generator out in turn\n"
    "      --threads N            threads to use (default: all cores)\n"
    "      --tol X                stop at this power mismatch, pu (default 1e-10)\n"
    "      --vmin X --vmax X      voltage limits, pu (default 0.95 and 1.10)\n"
    "      --out FILE.csv         one row per outage\n"
    "      --report FILE.html     a page to open in a browser: what happens for every outage,\n"
    "                             the worst ones, a table to search and sort\n"
    "      --open                 open that page in the browser when it is written\n"
    "      --voltages DIR         |V| of every bus for every outage, as raw float64, with the\n"
    "                             base case first (the layout tools/validate_n1.py reads)\n"
    "      --base-steps N         steps taken with the base-case factors before new ones are\n"
    "                             made (default 12; 0 = never, 1 = the first step only)\n"
    "      --top N                outages listed on the screen, worst first (default 10)\n"
    "  kron pf CASE.m [--tol X]   one load flow: voltages, losses, iterations\n"
    "  kron dump CASE.m           the case as the reader understood it, as CSV\n"
    "  kron version\n";

// A mistake on the command line (the usage text is shown), as opposed to a problem with the case.
struct UsageError : std::runtime_error {
  using std::runtime_error::runtime_error;
};

struct Args {
  std::string cmd, file, out, voltages, report;
  Options opt;
  int top = 10;
  bool open = false;       // open the report in the browser
  bool quick = false;      // kron CASE.m: report and results beside the case
};

// True when this program owns its console window (Windows: it was started by a double click
// or by dropping a file on it). That window closes when the program ends, so the user must
// be given time to read it.
bool own_console() {
#ifdef _WIN32
  DWORD ids[2];
  return GetConsoleProcessList(ids, 2) == 1;
#else
  return false;
#endif
}

void wait_if_own_console() {
  if (!own_console()) return;
  std::printf("\nPress Enter to close this window.");
  std::fflush(stdout);
  std::getchar();
}

bool open_in_browser(const std::string& given) {
  std::error_code ec;                        // the full path: "report.html" alone could be taken
  std::string path = std::filesystem::absolute(given, ec).string();   // for an option or a web address
  if (ec) path = given;
#ifdef _WIN32
  return reinterpret_cast<INT_PTR>(ShellExecuteA(nullptr, "open", path.c_str(), nullptr, nullptr,
                                                 SW_SHOWNORMAL)) > 32;
#else
  std::string quoted = "'";
  for (char ch : path) quoted += ch == '\'' ? std::string("'\\''") : std::string(1, ch);
  quoted += "'";
#ifdef __APPLE__
  const std::string cmd = "open " + quoted;
#else
  const std::string cmd = "xdg-open " + quoted + " >/dev/null 2>&1";
#endif
  return std::system(cmd.c_str()) == 0;
#endif
}

bool is_command(const std::string& s) {
  for (const char* c : {"n1", "pf", "dump", "version", "--version", "help", "--help", "-h"})
    if (s == c) return true;
  return false;
}

// Can a new file be written at this path? Tried by making it; nothing is left behind, and a
// file that is already there is not touched.
bool writable(const std::string& path) {
  std::error_code ec;
  const bool existed = std::filesystem::exists(path, ec);
  std::FILE* f = std::fopen(path.c_str(), "ab");
  if (!f) return false;
  std::fclose(f);
  if (!existed) std::filesystem::remove(path, ec);
  return true;
}

Args parse(int argc, char** argv) {
  Args a;
  a.opt.threads = static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));
  if (argc < 2) throw UsageError("");
  a.cmd = argv[1];
  int first = 2;
  if (!is_command(a.cmd)) {                  // kron CASE.m: the quick way
    if (a.cmd.empty() || a.cmd[0] == '-') throw UsageError("Unknown command '" + a.cmd + "'.");
    a.cmd = "n1";
    a.quick = a.open = a.opt.generators = true;
    first = 1;
  }
  for (int i = first; i < argc; ++i) {
    std::string s = argv[i];
    auto value = [&]() -> std::string {
      if (i + 1 >= argc) throw UsageError("Option " + s + " needs a value.");
      return argv[++i];
    };
    auto number = [&]() {
      std::string v = value();
      char* end = nullptr;
      double x = std::strtod(v.c_str(), &end);
      if (end == v.c_str() || *end) throw UsageError("Option " + s + ": '" + v + "' is not a number.");
      return x;
    };
    if (s == "--threads") a.opt.threads = static_cast<int>(number());
    else if (s == "--tol") a.opt.tol = number();
    else if (s == "--vmin") a.opt.vmin = number();
    else if (s == "--vmax") a.opt.vmax = number();
    else if (s == "--base-steps") a.opt.base_steps = static_cast<int>(number());
    else if (s == "--top") a.top = static_cast<int>(number());
    else if (s == "--out") a.out = value();
    else if (s == "--voltages") a.voltages = value();
    else if (s == "--report") a.report = value();
    else if (s == "--generators") a.opt.generators = true;
    else if (s == "--open") a.open = true;
    else if (s == "--no-open") a.open = false;
    else if (!s.empty() && s[0] == '-') throw UsageError("Unknown option " + s + ".");
    else if (a.file.empty()) a.file = s;
    else throw UsageError("Only one case file can be given.");
  }
  if (a.opt.threads < 1) throw UsageError("--threads must be at least 1.");
  if (!(a.opt.tol > 0)) throw UsageError("--tol must be greater than 0.");
  if (!(a.opt.vmin < a.opt.vmax)) throw UsageError("--vmin must be below --vmax.");
  return a;
}

// "12-15"; a second branch in service between the same two buses is "12-15 (2)".
std::string branch_name(const Case& c, int k) {
  int nth = 1;
  for (int j = 0; j < k; ++j)
    if (c.on[j] && c.from[j] == c.from[k] && c.to[j] == c.to[k]) ++nth;
  std::string name = std::to_string(c.num[c.from[k]]) + "-" + std::to_string(c.num[c.to[k]]);
  return nth > 1 ? name + " (" + std::to_string(nth) + ")" : name;
}

// "gen at 69"; a second generator in service at the same bus is "gen at 69 (2)".
std::string gen_name(const Case& c, int g) {
  int nth = 1;
  for (int j = 0; j < g; ++j)
    if (c.gen_bus[j] == c.gen_bus[g]) ++nth;
  std::string name = "gen at " + std::to_string(c.num[c.gen_bus[g]]);
  return nth > 1 ? name + " (" + std::to_string(nth) + ")" : name;
}

std::string outage_name(const Case& c, const Outage& o) {
  return o.gen >= 0 ? gen_name(c, o.gen) : branch_name(c, o.branch);
}

// Every outage of a run, branches first.
std::vector<const Outage*> all_outages(const N1Result& r) {
  std::vector<const Outage*> all;
  for (const Outage& o : r.outages) all.push_back(&o);
  for (const Outage& o : r.gen_outages) all.push_back(&o);
  return all;
}

void print_notes(const Case& c) {
  for (const auto& s : c.notes) std::printf("note: %s\n", s.c_str());
}

int cmd_dump(const Case& c) {
  std::printf("name,%s\nbase_mva,%.17g\n", c.name.c_str(), c.base_mva);
  std::printf("bus\nnum,type,vset,va_deg,pg,qg,pd,qd,gs,bs\n");
  const char* types[] = {"PQ", "PV", "Slack"};
  for (int i = 0; i < c.n_bus; ++i)
    std::printf("%d,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", c.num[i],
                types[static_cast<int>(c.type[i])], c.vset[i], c.va_deg[i], c.pg[i], c.qg[i],
                c.pd[i], c.qd[i], c.gs[i], c.bs[i]);
  std::printf("branch\nfile_row,from,to,r,x,b,tap,shift_deg,rate,in_service\n");
  for (int k = 0; k < c.n_branch; ++k)
    std::printf("%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d\n", c.file_row[k], c.from[k] + 1,
                c.to[k] + 1, c.r[k], c.x[k], c.b[k], c.tap[k], c.shift_deg[k], c.rate[k],
                static_cast<int>(c.on[k]));
  return 0;
}

int cmd_pf(const Case& c, const Args& a) {
  Engine eng(c, a.opt);
  const LoadFlow& b = eng.base();
  std::printf("%s: %d buses, %d branches\n", c.name.c_str(), c.n_bus, c.n_branch);
  print_notes(c);
  std::printf("converged in %d Newton steps (mismatch below %g pu)\n", b.iterations, a.opt.tol);
  std::printf("losses %.3f MW, lowest voltage %.4f pu at bus %d, %d bus(es) outside %.2f-%.2f pu, "
              "%d overload(s)\n", b.loss_mw, b.min_v, c.num[b.min_v_bus], b.violations,
              a.opt.vmin, a.opt.vmax, b.overloads);
  std::printf("bus,vm_pu,va_deg\n");
  for (int i = 0; i < c.n_bus; ++i) std::printf("%d,%.12f,%.10f\n", c.num[i], b.vm[i], b.va_deg[i]);
  return 0;
}

// One row per outage. A branch: its row in the file's branch matrix and its two buses. A
// generator: its row in the file's gen matrix and its bus; to_bus is empty.
void write_csv(const std::string& path, const Case& c, const N1Result& r) {
  std::FILE* f = std::fopen(path.c_str(), "wb");   // "b": the same bytes on every system
  if (!f) throw std::runtime_error("Cannot write " + path + ".");
  std::fprintf(f, "branch_row,from_bus,to_bus,status,violations,min_v_pu,min_v_bus,loss_mw,"
                  "overloads,lost_load_mw,buses_cut_off,newton_steps,factorizations,new_violations,"
                  "new_overloads,element\n");
  for (const Outage* p : all_outages(r)) {
    const Outage& o = *p;
    const bool gen = o.gen >= 0;
    const int row = gen ? c.gen_file_row[o.gen] : c.file_row[o.branch];
    const int from = c.num[gen ? c.gen_bus[o.gen] : c.from[o.branch]];
    const std::string to = gen ? "" : std::to_string(c.num[c.to[o.branch]]);
    const char* element = gen ? "generator" : "branch";
    if (o.status == Status::NoSolution)
      std::fprintf(f, "%d,%d,%s,%s,,,,,,,,%d,%d,,,%s\n", row, from, to.c_str(), status_name(o.status),
                   o.steps, o.factorizations, element);
    else
      std::fprintf(f, "%d,%d,%s,%s,%d,%.6f,%d,%.4f,%d,%.4f,%d,%d,%d,%d,%d,%s\n", row, from,
                   to.c_str(), status_name(o.status), o.violations, o.min_v, c.num[o.min_v_bus],
                   o.loss_mw, o.overloads, o.lost_load_mw, o.n_cut, o.steps, o.factorizations,
                   o.new_violations, o.new_overloads, element);
  }
  std::fclose(f);
}

// The report: the page of cpp/app/report.html with the results put in as JSON.
void write_report(const std::string& path, const Case& c, const Engine& eng, const N1Result& r,
                  const Args& a) {
  const std::string page = kReportTemplate, mark = "/*KRON_DATA*/null";
  size_t at = page.find(mark);
  if (at == std::string::npos) throw std::runtime_error("The report page has no place for the data.");
  std::string name;
  for (char ch : c.name)                               // letters, digits, _ . - only: safe in a page
    name += (std::isalnum(static_cast<unsigned char>(ch)) || ch == '_' || ch == '.' || ch == '-') ? ch : '_';
  const LoadFlow& b = eng.base();
  std::string j;
  char buf[256];
  auto add = [&](const char* fmt, auto... v) { std::snprintf(buf, sizeof buf, fmt, v...); j += buf; };
  j += "{\"case\":\"" + name + "\",\"version\":\"" KRON_VERSION "\",";   // not through buf: any length
  add("\"buses\":%d,\"threads\":%d,\"seconds\":%.4g,", c.n_bus, r.threads, r.run_seconds);
  add("\"tol\":%g,\"vmin\":%g,\"vmax\":%g,", a.opt.tol, a.opt.vmin, a.opt.vmax);
  add("\"base\":{\"min_v\":%.6f,\"min_v_bus\":%d,\"violations\":%d,\"overloads\":%d,\"loss_mw\":%.4f},",
      b.min_v, c.num[b.min_v_bus], b.violations, b.overloads, b.loss_mw);
  const std::vector<const Outage*> all = all_outages(r);
  auto column = [&](const char* key, auto value, const char* fmt) {
    j += "\"";
    j += key;
    j += "\":[";
    for (size_t q = 0; q < all.size(); ++q) {
      if (q) j += ',';
      add(fmt, value(*all[q]));
    }
    j += "]";
  };
  auto solved = [](const Outage& o) { return o.status != Status::NoSolution; };
  // kind 0: a branch (row, from, to); kind 1: a generator (its row, its bus, to = 0)
  column("kind", [&](const Outage& o) { return o.gen >= 0 ? 1 : 0; }, "%d"); j += ',';
  column("row", [&](const Outage& o) { return o.gen >= 0 ? c.gen_file_row[o.gen] : c.file_row[o.branch]; }, "%d"); j += ',';
  column("from", [&](const Outage& o) { return c.num[o.gen >= 0 ? c.gen_bus[o.gen] : c.from[o.branch]]; }, "%d"); j += ',';
  column("to", [&](const Outage& o) { return o.gen >= 0 ? 0 : c.num[c.to[o.branch]]; }, "%d"); j += ',';
  column("status", [&](const Outage& o) { return static_cast<int>(o.status); }, "%d"); j += ',';
  column("viol", [&](const Outage& o) { return o.violations; }, "%d"); j += ',';
  column("new_viol", [&](const Outage& o) { return o.new_violations; }, "%d"); j += ',';
  column("over", [&](const Outage& o) { return o.overloads; }, "%d"); j += ',';
  column("new_over", [&](const Outage& o) { return o.new_overloads; }, "%d"); j += ',';
  column("min_v", [&](const Outage& o) { return solved(o) ? o.min_v : 0.0; }, "%.5f"); j += ',';
  column("min_v_bus", [&](const Outage& o) { return solved(o) ? c.num[o.min_v_bus] : 0; }, "%d"); j += ',';
  column("loss", [&](const Outage& o) { return solved(o) ? o.loss_mw : 0.0; }, "%.2f"); j += ',';
  column("lost", [&](const Outage& o) { return o.lost_load_mw; }, "%.2f"); j += ',';
  column("cut", [&](const Outage& o) { return o.n_cut; }, "%d");
  j += "}";
  std::FILE* f = std::fopen(path.c_str(), "wb");   // "b": the same bytes on every system
  if (!f) throw std::runtime_error("Cannot write " + path + ".");
  std::fwrite(page.data(), 1, at, f);
  std::fwrite(j.data(), 1, j.size(), f);
  std::fwrite(page.data() + at + mark.size(), 1, page.size() - at - mark.size(), f);
  std::fclose(f);
}

void write_voltages(const std::string& dir, const Case& c, const Engine& eng, const N1Result& r) {
  std::string stem = dir + "/" + c.name + ".1";
  std::FILE* m = std::fopen((stem + ".meta.csv").c_str(), "wb");
  std::FILE* v = std::fopen((stem + ".vm.f64").c_str(), "wb");
  if (!m || !v) throw std::runtime_error("Cannot write to " + dir + " (does the folder exist?).");
  std::fprintf(m, "k,success,iterations,cut\n0,1,%d,0\n", eng.base().iterations);
  std::fwrite(eng.base().vm.data(), sizeof(double), c.n_bus, v);
  for (size_t q = 0; q < r.outages.size(); ++q) {
    const Outage& o = r.outages[q];
    std::fprintf(m, "%d,%d,%d,%d\n", c.file_row[o.branch], o.status == Status::NoSolution ? 0 : 1,
                 o.steps, o.n_cut);
    std::fwrite(r.vm.data() + q * c.n_bus, sizeof(double), c.n_bus, v);
  }
  std::fclose(m);
  std::fclose(v);
  if (r.gen_outages.empty()) return;
  stem = dir + "/" + c.name + "_gen.1";              // generator outages: k is the gen row
  m = std::fopen((stem + ".meta.csv").c_str(), "wb");
  v = std::fopen((stem + ".vm.f64").c_str(), "wb");
  if (!m || !v) throw std::runtime_error("Cannot write to " + dir + ".");
  std::fprintf(m, "k,success,iterations,cut\n0,1,%d,0\n", eng.base().iterations);
  std::fwrite(eng.base().vm.data(), sizeof(double), c.n_bus, v);
  for (size_t q = 0; q < r.gen_outages.size(); ++q) {
    const Outage& o = r.gen_outages[q];
    std::fprintf(m, "%d,%d,%d,0\n", c.gen_file_row[o.gen], o.status == Status::NoSolution ? 0 : 1, o.steps);
    std::fwrite(r.gen_vm.data() + q * c.n_bus, sizeof(double), c.n_bus, v);
  }
  std::fclose(m);
  std::fclose(v);
}

int cmd_n1(const Case& c, Args a) {
  a.opt.keep_voltages = !a.voltages.empty();
  auto t0 = std::chrono::steady_clock::now();
  Engine eng(c, a.opt);
  double t_base = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  N1Result r = eng.run();
  const LoadFlow& b = eng.base();

  int solved = 0, split = 0, none = 0, viol = 0, over = 0, flat = 0;
  long steps = 0, facts = 0;
  for (const Outage& o : r.outages) {
    solved += o.status == Status::Solved;
    split += o.status == Status::Islanded;
    none += o.status == Status::NoSolution;
    viol += o.status != Status::NoSolution && o.new_violations > 0;
    over += o.status != Status::NoSolution && o.new_overloads > 0;
  }
  int gsolved = 0, gnone = 0, gviol = 0, gover = 0;
  for (const Outage& o : r.gen_outages) {
    gsolved += o.status == Status::Solved;
    gnone += o.status == Status::NoSolution;
    gviol += o.status != Status::NoSolution && o.new_violations > 0;
    gover += o.status != Status::NoSolution && o.new_overloads > 0;
  }
  const std::vector<const Outage*> all = all_outages(r);
  for (const Outage* o : all) flat += o->flat_start, steps += o->steps, facts += o->factorizations;
  const int branches = static_cast<int>(r.outages.size());
  const int total = static_cast<int>(all.size());
  std::printf("%s: %d buses, %d branches in service, %d unknowns\n", c.name.c_str(), c.n_bus,
              branches, eng.unknowns());
  print_notes(c);
  std::printf("base case: %d Newton steps, losses %.2f MW, lowest voltage %.4f pu at bus %d, "
              "%d bus(es) outside %.2f-%.2f pu, %d overload(s)\n", b.iterations, b.loss_mw,
              b.min_v, c.num[b.min_v_bus], b.violations, a.opt.vmin, a.opt.vmax, b.overloads);
  std::printf("\nN-1: %d outages\n", branches);
  std::printf("  solved, grid intact        %7d\n", solved);
  std::printf("  solved, grid split         %7d   (the part still supplied is solved)\n", split);
  std::printf("  no load-flow solution      %7d\n", none);
  std::printf("  put a bus outside %.2f-%.2f pu that is inside in the base case  %d\n", a.opt.vmin,
              a.opt.vmax, viol);
  std::printf("  overload a branch that is within its rating in the base case  %d\n", over);
  if (a.opt.generators) {
    std::printf("\ngenerators: %d outages\n", static_cast<int>(r.gen_outages.size()));
    std::printf("  solved                     %7d\n", gsolved);
    std::printf("  no load-flow solution      %7d\n", gnone);
    std::printf("  put a bus outside the limits that is inside in the base case  %d\n", gviol);
    std::printf("  overload a branch that is within its rating in the base case  %d\n", gover);
  }

  // worst first: no solution, then lost load, new violations, new overloads, lowest voltage
  // (violations the base case already has are not held against an outage)
  std::vector<int> order(total);
  for (int i = 0; i < total; ++i) order[i] = i;
  auto rank = [&](int i) { return all[i]->status == Status::NoSolution ? 0 : 1; };
  std::stable_sort(order.begin(), order.end(), [&](int x, int y) {
    const Outage &p = *all[x], &q = *all[y];
    if (rank(x) != rank(y)) return rank(x) < rank(y);
    if (p.lost_load_mw != q.lost_load_mw) return p.lost_load_mw > q.lost_load_mw;
    if (p.new_violations != q.new_violations) return p.new_violations > q.new_violations;
    if (p.new_overloads != q.new_overloads) return p.new_overloads > q.new_overloads;
    return p.min_v < q.min_v;
  });
  int shown = std::min(a.top, total);
  if (shown > 0) {
    std::printf("\nworst %d outages\n", shown);
    std::printf("  %-16s %-12s %10s %10s %9s %9s %11s\n", "outage of", "status", "lost MW", "cut off",
                "new viol.", "new ovl.", "lowest V");
    for (int q = 0; q < shown; ++q) {
      const Outage& o = *all[order[q]];
      if (o.status == Status::NoSolution)
        std::printf("  %-16s %-12s\n", outage_name(c, o).c_str(), status_name(o.status));
      else
        std::printf("  %-16s %-12s %10.1f %10d %9d %9d %11.4f\n", outage_name(c, o).c_str(),
                    status_name(o.status), o.lost_load_mw, o.n_cut, o.new_violations,
                    o.new_overloads, o.min_v);
    }
  }
  std::printf("\ntime: base case and set-up %.3f s, N-1 %.3f s on %d thread(s), %.4f ms per outage\n",
              t_base + r.setup_seconds, r.run_seconds, r.threads,
              total ? r.run_seconds / total * 1e3 : 0.0);
  std::printf("work: %.2f Newton steps and %.3f new factorisations per outage, %d from a flat start\n",
              total ? double(steps) / total : 0.0, total ? double(facts) / total : 0.0, flat);
  if (!a.out.empty()) write_csv(a.out, c, r), std::printf("results: %s\n", a.out.c_str());
  if (!a.voltages.empty()) write_voltages(a.voltages, c, eng, r);
  if (!a.report.empty()) {
    write_report(a.report, c, eng, r, a);
    std::printf("report:  %s\n", a.report.c_str());
    if (a.open && !open_in_browser(a.report))
      std::printf("(could not open the browser: open that file yourself)\n");
  }
  return 0;
}

}  // namespace

int run(int argc, char** argv) {
  try {
    Args a = parse(argc, argv);
    if (a.cmd == "version" || a.cmd == "--version") {
      std::printf("kron %s\n", KRON_VERSION);
      return 0;
    }
    if (a.cmd == "help" || a.cmd == "--help" || a.cmd == "-h") {
      std::fputs(kUsage, stdout);
      return 0;
    }
    if (a.file.empty()) throw UsageError("Give a MATPOWER case file.");
    Case c = read_matpower_file(a.file);
    if (a.quick) {                           // results beside the case; in the temporary folder
      namespace fs = std::filesystem;        // if that place cannot be written to
      fs::path stem = fs::path(a.file).replace_extension();
      if (!writable(stem.string() + ".n1.html")) stem = fs::temp_directory_path() / stem.filename();
      if (a.report.empty()) a.report = stem.string() + ".n1.html";
      if (a.out.empty()) a.out = stem.string() + ".n1.csv";
    }
    if (a.cmd == "dump") return cmd_dump(c);
    if (a.cmd == "pf") return cmd_pf(c, a);
    return cmd_n1(c, a);
  } catch (const UsageError& e) {
    if (*e.what()) std::fprintf(stderr, "kron: %s\n\n", e.what());
    std::fputs(kUsage, stderr);
    return 2;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "kron: %s\n", e.what());
    return 2;
  }
}

int main(int argc, char** argv) {
  int code = run(argc, argv);
  wait_if_own_console();
  return code;
}
