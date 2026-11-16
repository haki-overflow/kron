#include "kron/case.hpp"

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace kron {
namespace {

using Rows = std::vector<std::vector<double>>;

std::string strip_comments(const std::string& text) {
  std::string out;
  out.reserve(text.size());
  bool skip = false;
  for (char ch : text) {
    if (ch == '%') skip = true;
    if (ch == '\n') skip = false;
    if (!skip) out.push_back(ch);
  }
  return out;
}

// Position just after "mpc.<field> =", or npos. "mpc.bus" must not match "mpc.bus_name".
size_t find_field(const std::string& t, const std::string& field) {
  const std::string key = "mpc." + field;
  for (size_t p = t.find(key); p != std::string::npos; p = t.find(key, p + 1)) {
    size_t q = p + key.size();
    while (q < t.size() && (t[q] == ' ' || t[q] == '\t')) ++q;
    if (q < t.size() && t[q] == '=') return q + 1;
  }
  return std::string::npos;
}

bool read_matrix(const std::string& t, const std::string& field, Rows& rows) {
  size_t p = find_field(t, field);
  if (p == std::string::npos) return false;
  size_t a = t.find('[', p);
  size_t z = a == std::string::npos ? a : t.find(']', a);
  if (z == std::string::npos) return false;
  std::vector<double> row;
  const char* s = t.c_str() + a + 1;
  const char* end = t.c_str() + z;
  while (s < end) {
    char ch = *s;
    if (ch == ';' || ch == '\n') {
      if (!row.empty()) rows.push_back(row), row.clear();
      ++s;
    } else if (ch == ' ' || ch == '\t' || ch == ',' || ch == '\r') {
      ++s;
    } else {
      char* next = nullptr;
      double v = std::strtod(s, &next);
      if (next == s || next > end)
        throw std::runtime_error("mpc." + field + " holds something that is not a number.");
      row.push_back(v);
      s = next;
    }
  }
  if (!row.empty()) rows.push_back(row);
  return true;
}

double col(const std::vector<double>& r, size_t j, double missing) {
  return j < r.size() ? r[j] : missing;
}

// A bus number as it stands in a file: a whole number that fits an int. Anything else (a
// fraction, NaN, 1e12) is named, not rounded.
long long bus_number(double x, const std::string& where) {
  if (!(std::isfinite(x) && x == std::floor(x) && std::fabs(x) < 2147483648.0))
    throw std::runtime_error("A bus number in " + where + " is not a whole number below "
                             "2,147,483,648.");
  return static_cast<long long>(x);
}

}  // namespace

Case read_matpower(const std::string& raw, const std::string& fallback_name) {
  const std::string t = strip_comments(raw);
  Case c;
  c.name = fallback_name;
  size_t f = t.find("function");
  if (f != std::string::npos) {                       // function mpc = <name>
    size_t eq = t.find('=', f);
    size_t nl = t.find('\n', f);
    if (eq != std::string::npos && (nl == std::string::npos || eq < nl)) {
      size_t a = eq + 1;
      while (a < t.size() && (t[a] == ' ' || t[a] == '\t')) ++a;
      size_t z = a;
      while (z < t.size() && (std::isalnum(static_cast<unsigned char>(t[z])) || t[z] == '_')) ++z;
      if (z > a) c.name = t.substr(a, z - a);
    }
  }
  size_t p = find_field(t, "baseMVA");
  if (p == std::string::npos)
    throw std::runtime_error("mpc.baseMVA not found: is this a MATPOWER case file?");
  c.base_mva = std::strtod(t.c_str() + p, nullptr);
  if (!(c.base_mva > 0)) throw std::runtime_error("The base MVA must be greater than 0.");

  Rows bus, gen, br;
  bool has_bus = read_matrix(t, "bus", bus), has_br = read_matrix(t, "branch", br);
  read_matrix(t, "gen", gen);
  if (!has_bus || bus.empty() || !has_br)
    throw std::runtime_error("mpc.bus or mpc.branch not found in the file.");
  for (const auto& r : bus)
    if (r.size() < 10) throw std::runtime_error("A row of mpc.bus has fewer than 10 columns.");

  // buses (type 4 left out)
  std::unordered_map<long long, int> at;              // file bus number -> row
  std::vector<int> ftype;
  int isolated = 0;
  for (const auto& r : bus) {
    const long long number = bus_number(r[0], "mpc.bus");
    if (!(r[1] == 1 || r[1] == 2 || r[1] == 3 || r[1] == 4))
      throw std::runtime_error("Bus " + std::to_string(number) + " has a type that is not 1 (PQ), "
                               "2 (PV), 3 (reference) or 4 (isolated).");
    int typ = static_cast<int>(r[1]);
    if (typ == 4) { ++isolated; continue; }
    for (int j : {2, 3, 4, 5, 7, 8})
      if (!std::isfinite(r[j]))
        throw std::runtime_error("Bus " + std::to_string(number) +
                                 " has a value that is not a finite number (column " +
                                 std::to_string(j + 1) + " of mpc.bus).");
    if (!at.emplace(number, static_cast<int>(c.num.size())).second)
      throw std::runtime_error("Bus number " + std::to_string(number) +
                               " appears more than once in mpc.bus.");
    c.num.push_back(static_cast<int>(r[0]));
    ftype.push_back(typ);
    c.pd.push_back(r[2] / c.base_mva);
    c.qd.push_back(r[3] / c.base_mva);
    c.gs.push_back(r[4] / c.base_mva);
    c.bs.push_back(r[5] / c.base_mva);
    c.vset.push_back(r[7]);
    c.va_deg.push_back(r[8]);
  }
  c.n_bus = static_cast<int>(c.num.size());
  if (isolated) c.notes.push_back(std::to_string(isolated) + " isolated bus(es) (type 4) were left out.");

  // generators: summed per bus; the first one in service gives the bus its voltage
  c.pg.assign(c.n_bus, 0.0);
  c.qg.assign(c.n_bus, 0.0);
  std::vector<char> held(c.n_bus, 0), holds(c.n_bus, 0);
  int gen_row = 0;
  for (const auto& g : gen) {
    ++gen_row;
    if (g.size() < 6) throw std::runtime_error("A row of mpc.gen has fewer than 6 columns.");
    auto it = at.find(bus_number(g[0], "mpc.gen"));
    if (it == at.end()) continue;
    int i = it->second;
    if (!(col(g, 7, 1.0) > 0)) continue;              // out of service
    if (!std::isfinite(g[1]) || !std::isfinite(g[2]) || !std::isfinite(g[5]))
      throw std::runtime_error("A generator at bus " + std::to_string(static_cast<long long>(g[0])) +
                               " has a P, Q or voltage that is not a finite number.");
    c.pg[i] += g[1] / c.base_mva;
    c.qg[i] += g[2] / c.base_mva;
    c.gen_bus.push_back(i);
    c.gen_file_row.push_back(gen_row);
    c.gen_p.push_back(g[1] / c.base_mva);
    c.gen_q.push_back(g[2] / c.base_mva);
    c.gen_v.push_back(g[5]);
    if (!held[i]) {
      held[i] = 1;
      c.vset[i] = g[5];
      if (ftype[i] == 2 || ftype[i] == 3) holds[i] = 1;
    }
  }
  c.n_gen = static_cast<int>(c.gen_bus.size());
  c.type.resize(c.n_bus);
  std::string lost;
  for (int i = 0; i < c.n_bus; ++i) {
    c.type[i] = ftype[i] == 3 ? BusType::Slack : holds[i] ? BusType::PV : BusType::PQ;
    if (ftype[i] == 2 && !held[i]) lost += (lost.empty() ? "" : ", ") + std::to_string(c.num[i]);
  }
  if (!lost.empty())
    c.notes.push_back("PV buses with no generator in service were made PQ: " + lost + ".");

  // branches
  int dropped = 0, row = 0;
  for (const auto& r : br) {
    ++row;
    if (r.size() < 5) throw std::runtime_error("A row of mpc.branch has fewer than 5 columns.");
    auto a = at.find(bus_number(r[0], "mpc.branch")), z = at.find(bus_number(r[1], "mpc.branch"));
    if (a == at.end() || z == at.end()) { ++dropped; continue; }
    double ratio = col(r, 8, 0.0);
    for (double v : {r[2], r[3], r[4], col(r, 5, 0.0), ratio, col(r, 9, 0.0)})
      if (!std::isfinite(v))
        throw std::runtime_error("Row " + std::to_string(row) + " of mpc.branch has a value "
                                 "that is not a finite number.");
    c.from.push_back(a->second);
    c.to.push_back(z->second);
    c.file_row.push_back(row);
    c.r.push_back(r[2]);
    c.x.push_back(r[3]);
    c.b.push_back(r[4]);
    c.rate.push_back(col(r, 5, 0.0));
    c.tap.push_back(ratio != 0.0 ? ratio : 1.0);
    c.shift_deg.push_back(col(r, 9, 0.0));
    c.on.push_back(col(r, 10, 1.0) > 0 ? 1 : 0);
  }
  c.n_branch = static_cast<int>(c.from.size());
  if (dropped)
    c.notes.push_back(std::to_string(dropped) +
                      " branch(es) refer to buses that are not in the file and were left out.");
  return c;
}

Case read_matpower_file(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("Cannot open " + path + ".");
  std::ostringstream ss;
  ss << in.rdbuf();
  std::string name = path;
  size_t slash = name.find_last_of("/\\");
  if (slash != std::string::npos) name = name.substr(slash + 1);
  size_t dot = name.find_last_of('.');
  if (dot != std::string::npos) name = name.substr(0, dot);
  return read_matpower(ss.str(), name);
}

void check(const Case& c) {
  if (c.n_bus == 0) throw std::runtime_error("There are no buses.");
  if (c.n_branch == 0) throw std::runtime_error("There are no branches.");
  std::string zero;
  for (int k = 0; k < c.n_branch; ++k)
    if (c.on[k] && c.r[k] == 0.0 && c.x[k] == 0.0)
      zero += (zero.empty() ? "" : ", ") + std::to_string(c.num[c.from[k]]) + "-" +
              std::to_string(c.num[c.to[k]]);
  if (!zero.empty())
    throw std::runtime_error("Series impedance must not be zero: R = X = 0 on branches " + zero + ".");

  // connected parts over the branches in service (union-find)
  std::vector<int> root(c.n_bus);
  for (int i = 0; i < c.n_bus; ++i) root[i] = i;
  auto find = [&](int i) {
    while (root[i] != i) i = root[i] = root[root[i]];
    return i;
  };
  for (int k = 0; k < c.n_branch; ++k)
    if (c.on[k]) root[find(c.from[k])] = find(c.to[k]);
  std::vector<int> slacks(c.n_bus, 0);
  int total = 0;
  for (int i = 0; i < c.n_bus; ++i)
    if (c.type[i] == BusType::Slack) ++slacks[find(i)], ++total;
  if (total == 0) throw std::runtime_error("No slack bus: one bus must be of type 3 (reference).");
  for (int i = 0; i < c.n_bus; ++i) {
    int s = slacks[find(i)];
    if (s == 0)
      throw std::runtime_error("The network is disconnected: bus " + std::to_string(c.num[i]) +
                               " has no path to a slack bus.");
    if (s > 1)
      throw std::runtime_error("More than one slack bus in one connected part of the network "
                               "(the part with bus " + std::to_string(c.num[i]) + ").");
  }
}

}  // namespace kron
