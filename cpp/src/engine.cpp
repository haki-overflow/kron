#include "kron/engine.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <thread>

#include "kron/lu.hpp"

namespace kron {
namespace {

const double kPi = 3.14159265358979323846;
const double kNaN = std::numeric_limits<double>::quiet_NaN();
const double kChord = 1e-3;   // below this mismatch, and falling tenfold a step, factors are reused

// e^{jx}. The angles change by little from one Newton step to the next, so the phasors are
// turned by the change (a short series below 0.03 rad, exact to round-off) instead of being
// recomputed with a sine and a cosine each.
inline cplx turn(double x) {
  if (std::fabs(x) < 0.03) {
    double x2 = x * x;
    return cplx(1.0 - x2 * (0.5 - x2 * (1.0 / 24 - x2 / 720)),
                x * (1.0 - x2 * (1.0 / 6 - x2 * (1.0 / 120 - x2 / 5040))));
  }
  return cplx(std::cos(x), std::sin(x));
}

double seconds_since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace

const char* status_name(Status s) {
  return s == Status::Solved ? "OK" : s == Status::Islanded ? "ISLANDED" : "NO SOLUTION";
}

// Everything one thread needs to solve outages; nothing here is shared.
struct Work {
  Factor base, cur, fresh;        // base-case factors; refactored in place; factored with pivoting
  std::vector<cplx> Yd, Vc, E, I;
  std::vector<double> V, f, y, Jx, Z, D, G, K, cvec;   // E: e^{j angle} per bus; V: |V|
  std::vector<char> fixed, mark;  // per slot / per bus
  std::vector<char> dark;         // per bus: cut off from every slack bus in this outage
  std::vector<int> fixed_slots, loc, M, buses;
  int m = 0;
  const JacPattern& P;            // the unknowns this work space solves for
  std::vector<cplx> S0;           // scheduled injection per bus (a generator outage changes one)

  Work(const Symbolic& s, const JacPattern& pattern, int n, size_t nnzY, int low_rank)
      : base(s), cur(s), fresh(s), Yd(nnzY), Vc(n), E(n), I(n), V(n), f(pattern.N), y(pattern.N),
        Jx(pattern.Ai.size()), Z(static_cast<size_t>(low_rank) * pattern.N), fixed(pattern.N, 0),
        mark(n, 0), dark(n, 0), loc(pattern.N, -1), P(pattern) {}
};

struct Engine::Impl {
  const Case c;                    // a copy: the caller's case may go away
  Options opt;
  Ybus Y;
  JacPattern P;                    // branch outages: slots only for the unknowns of the base case
  JacPattern PU;                   // generator outages: a slot for every bus (types change)
  CutSets cuts;
  std::unique_ptr<Symbolic> sym, symU;
  std::vector<cplx> S0;
  std::vector<double> V0, Vb, J0x, J0Ux;
  std::vector<int> fixedU;         // the slots of PU held fixed in the base case
  int first_pv = -1, slacks_with_gen = 0;
  std::vector<cplx> E0, Eb;        // e^{j angle} per bus at a flat start and in the base case
  std::vector<int> on_rows;
  std::vector<char> base_viol, base_over;   // per bus / branch: outside its limit in the base case
  LoadFlow base;

  Impl(const Case& cs, const Options& o) : c(cs), opt(o) {}

  // A work space for branch outages (universal false) or generator outages (true).
  std::unique_ptr<Work> make_work(bool with_base, bool universal = false) const {
    auto w = std::make_unique<Work>(universal ? *symU : *sym, universal ? PU : P, c.n_bus,
                                    Y.val.size(), universal ? 0 : opt.low_rank);
    std::copy(Y.val.begin(), Y.val.end(), w->Yd.begin());
    w->S0 = S0;
    const std::vector<double>& J0 = universal ? J0Ux : J0x;
    if (with_base && (!w->base.factor(J0.data()) || !w->cur.factor(J0.data())))
      throw std::runtime_error("The base-case Jacobian is singular.");
    if (universal) set_fixed(*w, fixedU);
    return w;
  }

  void set_fixed(Work& w, const std::vector<int>& slots) const {
    for (int s : w.fixed_slots) w.fixed[s] = 0;
    w.fixed_slots = slots;
    for (int s : slots) w.fixed[s] = 1;
  }

  // Power mismatch on the free slots at (w.V, w.E): fills Vc, I and f; returns max |f|.
  double mismatch(Work& w) const {
    const int n = c.n_bus;
    for (int i = 0; i < n; ++i) w.Vc[i] = w.V[i] * w.E[i];
    double err = 0.0;
    for (int i = 0; i < n; ++i) {
      cplx cur(0.0, 0.0);
      for (int e = Y.ptr[i]; e < Y.ptr[i + 1]; ++e) cur += w.Yd[e] * w.Vc[Y.idx[e]];
      w.I[i] = cur;
      cplx s = w.Vc[i] * std::conj(cur) - w.S0[i];
      int a = w.P.pa[i], q = w.P.pm[i];
      if (a >= 0) {
        double v = w.fixed[a] ? 0.0 : s.real();
        w.f[a] = v;
        err = std::isfinite(v) ? std::max(err, std::fabs(v)) : std::numeric_limits<double>::infinity();
      }
      if (q >= 0) {
        double v = w.fixed[q] ? 0.0 : s.imag();
        w.f[q] = v;
        err = std::isfinite(v) ? std::max(err, std::fabs(v)) : std::numeric_limits<double>::infinity();
      }
    }
    return err;
  }

  // The four Jacobian contributions of Ybus entry e = (i, k) at the point in w.
  //   dS_i/dθ_k   = -j Vc_i conj(Y_ik Vc_k)  + (i = k) j Vc_i conj(I_i)
  //   dS_i/d|V|_k =  Vc_i conj(Y_ik E_k)     + (i = k) conj(I_i) E_i
  inline void entry(const Work& w, int i, int e, cplx& dth, cplx& dv) const {
    int k = Y.idx[e];
    cplx vi = w.Vc[i];
    dth = cplx(0.0, -1.0) * vi * std::conj(w.Yd[e] * w.Vc[k]);
    dv = vi * std::conj(w.Yd[e] * w.E[k]);
    if (k == i) {
      dth += cplx(0.0, 1.0) * vi * std::conj(w.I[i]);
      dv += std::conj(w.I[i]) * w.E[i];
    }
  }

  // Jacobian values at the point of the last mismatch(); fixed slots get identity rows and columns.
  void jacobian(Work& w, double* Ax) const {
    for (int i = 0; i < c.n_bus; ++i)
      for (int e = Y.ptr[i]; e < Y.ptr[i + 1]; ++e) {
        cplx dth, dv;
        entry(w, i, e, dth, dv);
        const auto& m = w.P.map[e];
        if (m[0] >= 0) Ax[m[0]] = dth.real();
        if (m[1] >= 0) Ax[m[1]] = dv.real();
        if (m[2] >= 0) Ax[m[2]] = dth.imag();
        if (m[3] >= 0) Ax[m[3]] = dv.imag();
      }
    for (int s : w.fixed_slots) {
      for (int p = w.P.Ap[s]; p < w.P.Ap[s + 1]; ++p) Ax[p] = 0.0;
      for (int q = w.P.rptr[s]; q < w.P.rptr[s + 1]; ++q) Ax[w.P.rpos[q]] = 0.0;
      Ax[w.P.diag[s]] = 1.0;
    }
  }

  void update(Work& w, const double* dx) const {
    for (int a = 0; a < w.P.na; ++a) w.E[w.P.ang[a]] *= turn(-dx[a]);
    for (int q = w.P.na; q < w.P.N; ++q) w.V[w.P.mag[q - w.P.na]] -= dx[q];
  }

  // Newton-Raphson with new factors. pivot: a flat start, far from the base case: the first
  // step factorises with pivoting and the later ones keep that pivot order; otherwise refactor
  // in the base case's pivot order and, once the mismatch is small and falling fast, reuse the
  // last factors. A refactorisation that comes out badly conditioned is done again with
  // pivoting. A run whose best mismatch has not improved by a tenth in opt.patience steps is
  // given up: a converging Newton iteration improves at nearly every step.
  bool newton(Work& w, int max_it, bool pivot, Outage* out) const {
    Factor* lu = nullptr;
    double last = std::numeric_limits<double>::infinity(), best = last;
    int since_best = 0;
    for (int it = 0; it < max_it; ++it) {
      double err = mismatch(w);
      if (err < opt.tol) return true;
      if (!std::isfinite(err)) return false;
      if (err < 0.9 * best) best = err, since_best = 0;
      else if (++since_best >= opt.patience) return false;
      if (!(lu && !pivot && err < std::min(kChord, 0.1 * last))) {
        jacobian(w, w.Jx.data());
        if (out) ++out->factorizations;
        if (pivot) {
          if (!(it > 0 && w.fresh.refactor(w.Jx.data())) && !w.fresh.factor(w.Jx.data())) return false;
          lu = &w.fresh;
        } else if (w.cur.refactor(w.Jx.data())) {
          lu = &w.cur;
        } else {
          if (!w.fresh.factor(w.Jx.data())) return false;
          lu = &w.fresh;
        }
      }
      last = err;
      std::copy(w.f.begin(), w.f.end(), w.y.begin());
      lu->solve(w.y.data());
      update(w, w.y.data());
      if (out) ++out->steps;
    }
    return false;
  }

  // The outage of branch k changes the base Jacobian J0 only in the rows and columns of a
  // few slots M (the branch's ends and the buses cut off): J = J0 + P D P^T with P the columns
  // M of the identity. Then J^-1 f = y - Z K y_M with y = J0^-1 f, Z = J0^-1 P and
  // K = (I + D Z_M)^-1 D (Woodbury). Sets up M, Z and K at the point of the last mismatch();
  // false when too many slots change or the small system is singular.
  bool low_rank(Work& w, int k) const {
    w.buses.clear();
    auto add = [&](int b) {
      if (!w.mark[b]) w.mark[b] = 1, w.buses.push_back(b);
    };
    add(c.from[k]);
    add(c.to[k]);
    for (const int* b = cuts.begin(k); b != cuts.end(k); ++b) add(*b);
    w.M.clear();
    for (int b : w.buses) {
      if (w.P.pa[b] >= 0) w.loc[w.P.pa[b]] = static_cast<int>(w.M.size()), w.M.push_back(w.P.pa[b]);
      if (w.P.pm[b] >= 0) w.loc[w.P.pm[b]] = static_cast<int>(w.M.size()), w.M.push_back(w.P.pm[b]);
    }
    const int m = w.m = static_cast<int>(w.M.size());
    bool ok = m <= opt.low_rank;
    if (ok && m > 0) {
      w.D.assign(static_cast<size_t>(m) * m, 0.0);
      for (int i : w.buses)
        for (int e = Y.ptr[i]; e < Y.ptr[i + 1]; ++e) {
          int kk = Y.idx[e];
          if (!w.mark[kk]) continue;
          cplx dth, dv;
          entry(w, i, e, dth, dv);
          const double val[4] = {dth.real(), dv.real(), dth.imag(), dv.imag()};
          const int rows[4] = {w.P.pa[i], w.P.pa[i], w.P.pm[i], w.P.pm[i]};
          const int cols[4] = {w.P.pa[kk], w.P.pm[kk], w.P.pa[kk], w.P.pm[kk]};
          for (int b = 0; b < 4; ++b) {
            int r = rows[b], cc = cols[b];
            if (r < 0 || cc < 0) continue;
            double v = (w.fixed[r] || w.fixed[cc]) ? (r == cc ? 1.0 : 0.0) : val[b];
            w.D[static_cast<size_t>(w.loc[r]) * m + w.loc[cc]] = v - J0x[w.P.map[e][b]];
          }
        }
      const size_t N = w.P.N;
      std::fill(w.Z.begin(), w.Z.begin() + m * N, 0.0);
      for (int j = 0; j < m; ++j) w.Z[j * N + w.M[j]] = 1.0;
      w.base.solve(w.Z.data(), m);
      w.G.assign(static_cast<size_t>(m) * m, 0.0);
      for (int a = 0; a < m; ++a)
        for (int b = 0; b < m; ++b) {
          double s = a == b ? 1.0 : 0.0;
          for (int q = 0; q < m; ++q) s += w.D[static_cast<size_t>(a) * m + q] * w.Z[b * N + w.M[q]];
          w.G[static_cast<size_t>(a) * m + b] = s;
        }
      w.K = w.D;
      ok = dense_solve(m, w.G, w.K, m);
    }
    for (int b : w.buses) w.mark[b] = 0;
    for (int s : w.M) w.loc[s] = -1;
    return ok;
  }

  // w.y -= sum over a of w.cvec[a] * (column a of Z), in one pass over the vectors.
  void axpy_columns(Work& w, int m) const {
    const size_t N = w.P.N;
    const double* z = w.Z.data();
    double* y = w.y.data();
    int a = 0;
    for (; a + 4 <= m; a += 4) {
      const double c0 = w.cvec[a], c1 = w.cvec[a + 1], c2 = w.cvec[a + 2], c3 = w.cvec[a + 3];
      const double *z0 = z + a * N, *z1 = z0 + N, *z2 = z1 + N, *z3 = z2 + N;
      for (size_t q = 0; q < N; ++q) y[q] -= c0 * z0[q] + c1 * z1[q] + c2 * z2[q] + c3 * z3[q];
    }
    for (; a < m; ++a) {
      const double ca = w.cvec[a];
      const double* za = z + a * N;
      for (size_t q = 0; q < N; ++q) y[q] -= ca * za[q];
    }
  }

  // From the base-case solution: steps with the base factors and the low-rank correction
  // while they converge well, then Newton-Raphson with new factors.
  bool warm(Work& w, int k, Outage& out) const {
    double err = mismatch(w);
    if (err < opt.tol) return true;
    if (!std::isfinite(err)) return false;
    if (opt.base_steps > 0 && low_rank(w, k)) {
      const int m = w.m;
      const double err0 = err;
      double last = std::numeric_limits<double>::infinity();
      w.cvec.resize(m);
      for (int it = 0; it < opt.base_steps; ++it) {
        if (it > 0) {
          err = mismatch(w);
          if (err < opt.tol) return true;
          if (!std::isfinite(err) || (it >= 2 && err > 0.5 * last)) break;
        }
        last = err;
        // y = J0^-1 f. At the base-case solution the mismatch is zero except at the slots M
        // (only the ends of the branch lost a flow), so the first y is a combination of the
        // columns of Z and needs no solve.
        if (it == 0) {
          std::fill(w.y.begin(), w.y.end(), 0.0);
          for (int a = 0; a < m; ++a) w.cvec[a] = -w.f[w.M[a]];
          axpy_columns(w, m);
        } else {
          std::copy(w.f.begin(), w.f.end(), w.y.begin());
          w.base.solve(w.y.data());
        }
        for (int a = 0; a < m; ++a) {
          double s = 0.0;
          for (int b = 0; b < m; ++b) s += w.K[static_cast<size_t>(a) * m + b] * w.y[w.M[b]];
          w.cvec[a] = s;
        }
        axpy_columns(w, m);
        update(w, w.y.data());
        ++out.steps;
      }
      err = mismatch(w);
      if (err < opt.tol) return true;
      if (!(err < err0)) start(w, k, true);          // no progress: back to the base case
    }
    return newton(w, opt.warm_iter, false, &out);
  }

  // The starting point of an outage: the base-case solution (warm) or a flat start; buses
  // cut off are held at zero.
  void start(Work& w, int k, bool from_base) const {
    w.V = from_base ? Vb : V0;
    w.E = from_base ? Eb : E0;
    if (k >= 0)
      for (const int* b = cuts.begin(k); b != cuts.end(k); ++b) w.V[*b] = 0.0, w.E[*b] = 1.0;
  }

  // What a solved state means for the operator: voltages outside the limits, losses, overloads.
  // skip: a branch row left out of the flows (the one that is out), or -1.
  // mark: record which buses and branches are outside their limits (the base case);
  // otherwise new_violations / new_overloads count those that are not outside in the base case.
  void summarise(const Work& w, int skip, double& loss_mw, int& overloads, int& violations,
                 double& min_v, int& min_bus, int* new_viol, int* new_over,
                 std::vector<char>* mark_viol = nullptr, std::vector<char>* mark_over = nullptr) const {
    double loss = 0.0;
    overloads = 0;
    if (new_viol) *new_viol = 0;
    if (new_over) *new_over = 0;
    for (int j = 0; j < c.n_branch; ++j) {
      if (!c.on[j] || j == skip || Y.pos[j][0] < 0) continue;
      cplx vf = w.Vc[c.from[j]], vt = w.Vc[c.to[j]];
      cplx sf = vf * std::conj(Y.y4[j][0] * vf + Y.y4[j][2] * vt);
      cplx st = vt * std::conj(Y.y4[j][1] * vt + Y.y4[j][3] * vf);
      loss += sf.real() + st.real();
      if (c.rate[j] > 0) {
        double lim = (c.rate[j] + 1e-9) / c.base_mva;
        if (std::max(std::norm(sf), std::norm(st)) > lim * lim) {
          ++overloads;
          if (mark_over) (*mark_over)[j] = 1;
          if (new_over && !base_over[j]) ++*new_over;
        }
      }
    }
    loss_mw = loss * c.base_mva;
    violations = 0;
    min_v = std::numeric_limits<double>::infinity();
    min_bus = -1;
    for (int i = 0; i < c.n_bus; ++i) {
      if (w.dark[i]) continue;                       // cut off
      if (w.V[i] < opt.vmin || w.V[i] > opt.vmax) {
        ++violations;
        if (mark_viol) (*mark_viol)[i] = 1;
        if (new_viol && !base_viol[i]) ++*new_viol;
      }
      if (w.V[i] < min_v) min_v = w.V[i], min_bus = i;
    }
  }

  Outage solve(Work& w, int k, double* vm) const {
    Outage out;
    out.branch = k;
    // the outage: four entries of this thread's copy of Ybus, put back at the end
    if (Y.pos[k][0] >= 0)
      for (int q = 0; q < 4; ++q) w.Yd[Y.pos[k][q]] -= Y.y4[k][q];
    out.n_cut = cuts.size(k);
    for (const int* b = cuts.begin(k); b != cuts.end(k); ++b) {
      out.lost_load_mw += c.pd[*b] * c.base_mva;
      w.dark[*b] = 1;
      for (int s : {w.P.pa[*b], w.P.pm[*b]})
        if (s >= 0) w.fixed[s] = 1, w.fixed_slots.push_back(s);
    }
    start(w, k, true);
    bool ok = warm(w, k, out);
    if (!ok) {
      out.flat_start = true;
      start(w, k, false);
      ok = newton(w, opt.max_iter, true, &out);
    }
    if (ok) {
      out.status = out.n_cut ? Status::Islanded : Status::Solved;
      summarise(w, k, out.loss_mw, out.overloads, out.violations, out.min_v, out.min_v_bus,
                &out.new_violations, &out.new_overloads);
    }
    if (vm) {
      for (int i = 0; i < c.n_bus; ++i) vm[i] = ok ? w.V[i] : kNaN;
      if (ok)
        for (const int* b = cuts.begin(k); b != cuts.end(k); ++b) vm[*b] = kNaN;
    }
    for (int s : w.fixed_slots) w.fixed[s] = 0;
    w.fixed_slots.clear();
    for (const int* b = cuts.begin(k); b != cuts.end(k); ++b) w.dark[*b] = 0;
    if (Y.pos[k][0] >= 0)
      for (int q = 0; q < 4; ++q) w.Yd[Y.pos[k][q]] = Y.val[Y.pos[k][q]];
    return out;
  }

  // The outage of generator g, on a work space of the every-bus pattern PU.
  // Its power leaves the bus's schedule. If it was the bus's last generator the bus stops
  // holding its voltage: a PV bus becomes PQ; a slack bus becomes PQ too and, if no other
  // slack bus has a generator, the first PV bus takes over as slack at its base-case angle
  // (MATPOWER's rule). Otherwise the bus keeps its type, at the first remaining generator's
  // set-point.
  Outage solve_gen(Work& w, int g, double* vm) const {
    Outage out;
    out.gen = g;
    const int b = c.gen_bus[g], n = c.n_bus;
    int left = 0;
    double p = 0.0, q = 0.0, vset = 0.0;
    for (int j = 0; j < c.n_gen; ++j)
      if (j != g && c.gen_bus[j] == b) {
        if (!left) vset = c.gen_v[j];
        ++left, p += c.gen_p[j], q += c.gen_q[j];
      }
    w.S0[b] = cplx(p - c.pd[b], q - c.qd[b]);
    const BusType was = c.type[b];
    int new_slack = -1;
    bool frees = false, possible = true;       // frees: b stops holding its voltage
    if (was != BusType::PQ && left == 0) {
      frees = true;
      if (was == BusType::Slack && slacks_with_gen <= 1) {
        new_slack = first_pv;
        possible = new_slack >= 0;             // nothing left to hold the reference
      }
    }
    const bool moved = was != BusType::PQ && left > 0 && vset != c.vset[b];
    std::vector<int>& slots = w.buses;         // scratch: the fixed slots of this outage
    if (frees) {
      slots.clear();
      for (int s : fixedU)
        if (!(s == PU.pm[b] || (was == BusType::Slack && s == PU.pa[b]))) slots.push_back(s);
      if (new_slack >= 0) slots.push_back(PU.pa[new_slack]);
      std::vector<int> now = slots;
      set_fixed(w, now);
    }
    auto begin = [&](bool from_base) {
      w.V = from_base ? Vb : V0;
      w.E = from_base ? Eb : E0;
      if (frees && !from_base) w.V[b] = 1.0;
      if (moved) w.V[b] = vset;
      if (!from_base && new_slack >= 0) w.E[new_slack] = Eb[new_slack];
    };
    bool ok = false;
    if (possible) {
      begin(true);
      if (!frees && !moved) {
        // nothing but the schedule changed: the base-case factors are the Jacobian's at the
        // starting point, so steps with them come first
        double last = std::numeric_limits<double>::infinity();
        for (int it = 0; it < opt.base_steps && !ok; ++it) {
          double err = mismatch(w);
          if (err < opt.tol) { ok = true; break; }
          if (!std::isfinite(err) || (it >= 2 && err > 0.5 * last)) break;
          last = err;
          std::copy(w.f.begin(), w.f.end(), w.y.begin());
          w.base.solve(w.y.data());
          update(w, w.y.data());
          ++out.steps;
        }
        if (!ok && !(mismatch(w) < std::numeric_limits<double>::infinity())) begin(true);
      }
      if (!ok) ok = newton(w, opt.warm_iter, false, &out);
      if (!ok) {
        out.flat_start = true;
        begin(false);
        ok = newton(w, opt.max_iter, true, &out);
      }
    }
    if (ok) {
      out.status = Status::Solved;
      summarise(w, -1, out.loss_mw, out.overloads, out.violations, out.min_v, out.min_v_bus,
                &out.new_violations, &out.new_overloads);
    }
    if (vm)
      for (int i = 0; i < n; ++i) vm[i] = ok ? w.V[i] : kNaN;
    w.S0[b] = S0[b];
    if (frees) set_fixed(w, fixedU);
    return out;
  }
};

Engine::Engine(const Case& given, const Options& opt) : p_(new Impl(given, opt)) {
  check(given);
  Impl& d = *p_;
  const Case& c = d.c;
  d.opt.threads = std::max(1, d.opt.threads);
  d.opt.low_rank = std::max(0, d.opt.low_rank);
  d.opt.patience = std::max(2, d.opt.patience);
  d.Y = build_ybus(c);
  d.P = build_jacobian_pattern(c, d.Y);
  d.cuts = find_cut_sets(c);
  d.sym = std::make_unique<Symbolic>(d.P.N, d.P.Ap, d.P.Ai);
  const int n = c.n_bus;
  d.S0.resize(n);
  d.V0.resize(n);
  d.E0.resize(n);
  for (int i = 0; i < n; ++i) {
    d.S0[i] = cplx(c.pg[i] - c.pd[i], c.qg[i] - c.qd[i]);
    d.V0[i] = c.type[i] == BusType::PQ ? 1.0 : c.vset[i];
    d.E0[i] = c.type[i] == BusType::Slack ? std::polar(1.0, c.va_deg[i] * kPi / 180.0) : cplx(1.0, 0.0);
  }
  for (int k = 0; k < c.n_branch; ++k)
    if (c.on[k]) d.on_rows.push_back(k);

  // the base case, from a flat start
  auto w = d.make_work(false);
  w->S0 = d.S0;
  w->V = d.V0;
  w->E = d.E0;
  Outage count;
  d.base.ok = d.P.N == 0 ? true : d.newton(*w, d.opt.max_iter, true, &count);
  d.base.iterations = count.steps;
  if (!d.base.ok)
    throw std::runtime_error("The base case has no load-flow solution (Newton-Raphson from a "
                             "flat start did not converge), so there is nothing to compare "
                             "the outages with.");
  d.mismatch(*w);
  d.J0x.resize(d.P.Ai.size());
  d.jacobian(*w, d.J0x.data());
  d.Vb = w->V;
  d.Eb = w->E;
  d.base.vm = w->V;
  d.base.va_deg.resize(n);
  for (int i = 0; i < n; ++i) d.base.va_deg[i] = std::arg(w->E[i]) * 180.0 / kPi;
  d.base_viol.assign(n, 0);
  d.base_over.assign(c.n_branch, 0);
  d.summarise(*w, -1, d.base.loss_mw, d.base.overloads, d.base.violations, d.base.min_v,
              d.base.min_v_bus, nullptr, nullptr, &d.base_viol, &d.base_over);

  if (d.opt.generators && c.n_gen > 0) {       // the every-bus system for generator outages
    d.PU = build_jacobian_pattern(c, d.Y, true);
    d.symU = std::make_unique<Symbolic>(d.PU.N, d.PU.Ap, d.PU.Ai);
    std::vector<char> has_gen(n, 0);
    for (int j = 0; j < c.n_gen; ++j) has_gen[c.gen_bus[j]] = 1;
    for (int i = 0; i < n; ++i) {
      if (c.type[i] == BusType::Slack) d.fixedU.push_back(d.PU.pa[i]), d.slacks_with_gen += has_gen[i];
      if (c.type[i] != BusType::PQ) d.fixedU.push_back(d.PU.pm[i]);
      if (c.type[i] == BusType::PV && d.first_pv < 0) d.first_pv = i;
    }
    auto u = d.make_work(false, true);
    d.set_fixed(*u, d.fixedU);
    u->V = d.Vb;
    u->E = d.Eb;
    d.mismatch(*u);
    d.J0Ux.resize(d.PU.Ai.size());
    d.jacobian(*u, d.J0Ux.data());
  }
}

Engine::~Engine() = default;

const LoadFlow& Engine::base() const { return p_->base; }
const CutSets& Engine::cut_sets() const { return p_->cuts; }
int Engine::unknowns() const { return p_->P.N; }

Outage Engine::outage(int k, std::vector<double>* vm) const {
  const Impl& d = *p_;
  if (k < 0 || k >= d.c.n_branch || !d.c.on[k])
    throw std::runtime_error("That branch is not in service.");
  auto w = d.make_work(true);
  if (vm) vm->resize(d.c.n_bus);
  return d.solve(*w, k, vm ? vm->data() : nullptr);
}

Outage Engine::gen_outage(int g, std::vector<double>* vm) const {
  const Impl& d = *p_;
  if (!d.symU) throw std::runtime_error("The engine was not set up for generator outages.");
  if (g < 0 || g >= d.c.n_gen) throw std::runtime_error("There is no such generator.");
  auto w = d.make_work(true, true);
  if (vm) vm->resize(d.c.n_bus);
  return d.solve_gen(*w, g, vm ? vm->data() : nullptr);
}

N1Result Engine::run() const {
  const Impl& d = *p_;
  N1Result res;
  const int branches = static_cast<int>(d.on_rows.size());
  const int gens = d.symU ? d.c.n_gen : 0;
  const int total = branches + gens;
  const size_t n = d.c.n_bus;
  res.outages.resize(branches);
  res.gen_outages.resize(gens);
  if (d.opt.keep_voltages) {
    res.vm.resize(static_cast<size_t>(branches) * n);
    res.gen_vm.resize(static_cast<size_t>(gens) * n);
  }
  // no more threads than outages, nor than four per core (more only take turns)
  const int cores = static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));
  const int threads = res.threads = std::min({d.opt.threads, std::max(1, total), 4 * cores});
  auto t0 = std::chrono::steady_clock::now();
  std::vector<std::unique_ptr<Work>> works(threads), gworks(threads);
  for (auto& w : works) w = d.make_work(true);
  if (gens)
    for (auto& w : gworks) w = d.make_work(true, true);
  res.setup_seconds = seconds_since(t0);

  t0 = std::chrono::steady_clock::now();
  std::atomic<int> next(0);
  const int chunk = 8;
  auto job = [&](int t) {
    Work& w = *works[t];
    for (;;) {
      int a = next.fetch_add(chunk);
      if (a >= total) break;
      for (int q = a; q < std::min(total, a + chunk); ++q) {
        if (q < branches)
          res.outages[q] = d.solve(w, d.on_rows[q], d.opt.keep_voltages ? res.vm.data() + q * n : nullptr);
        else
          res.gen_outages[q - branches] = d.solve_gen(*gworks[t], q - branches,
              d.opt.keep_voltages ? res.gen_vm.data() + (q - branches) * n : nullptr);
      }
    }
  };
  std::vector<std::thread> pool;
  for (int t = 1; t < threads; ++t) pool.emplace_back(job, t);
  job(0);
  for (auto& th : pool) th.join();
  res.run_seconds = seconds_since(t0);
  return res;
}

}  // namespace kron
