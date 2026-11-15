#include "kron/lu.hpp"

#include <cmath>
#include <stdexcept>
#include <utility>

#include <klu.h>

namespace kron {
namespace {
klu_symbolic* sym(void* p) { return static_cast<klu_symbolic*>(p); }
klu_numeric* num(void* p) { return static_cast<klu_numeric*>(p); }
}  // namespace

Symbolic::Symbolic(int n, const std::vector<int>& Ap, const std::vector<int>& Ai)
    : n_(n), Ap_(Ap), Ai_(Ai) {
  klu_common cm;
  klu_defaults(&cm);
  cm.btf = 0;                            // one block: L and U are the whole factors
  sym_ = klu_analyze(n, const_cast<int*>(Ap.data()), const_cast<int*>(Ai.data()), &cm);
  if (!sym_) throw std::runtime_error("The sparse solver could not analyse the Jacobian.");
}

Symbolic::~Symbolic() {
  klu_common cm;
  klu_defaults(&cm);
  klu_symbolic* s = sym(sym_);
  if (s) klu_free_symbolic(&s, &cm);
}

Factor::Factor(const Symbolic& s) : s_(s) {
  auto* cm = new klu_common;
  klu_defaults(cm);
  cm->btf = 0;
  cm->scale = -1;                        // no row scaling: P A Q = L U exactly
  common_ = cm;
}

Factor::~Factor() {
  auto* cm = static_cast<klu_common*>(common_);
  klu_numeric* nm = num(num_);
  if (nm) klu_free_numeric(&nm, cm);
  delete cm;
}

bool Factor::factor(const double* Ax) {
  auto* cm = static_cast<klu_common*>(common_);
  klu_numeric* nm = num(num_);
  if (nm) klu_free_numeric(&nm, cm);
  nm = klu_factor(const_cast<int*>(s_.Ap_.data()), const_cast<int*>(s_.Ai_.data()),
                  const_cast<double*>(Ax), sym(s_.sym_), cm);
  if (nm && cm->status != KLU_OK) klu_free_numeric(&nm, cm);       // singular
  num_ = nm;
  return num_ != nullptr && extract();
}

bool Factor::refactor(const double* Ax) {
  auto* cm = static_cast<klu_common*>(common_);
  if (!num_) return factor(Ax);
  int ok = klu_refactor(const_cast<int*>(s_.Ap_.data()), const_cast<int*>(s_.Ai_.data()),
                        const_cast<double*>(Ax), sym(s_.sym_), num(num_), cm);
  if (!ok || cm->status != KLU_OK) return false;
  klu_rcond(sym(s_.sym_), num(num_), cm);
  return cm->rcond > 1e-13 && extract();
}

// Copies KLU's factors into plain compressed columns: L without its unit diagonal, U without
// its diagonal, which is kept inverted.
bool Factor::extract() {
  auto* cm = static_cast<klu_common*>(common_);
  klu_numeric* nm = num(num_);
  const int n = s_.n_;
  std::vector<int> lp(n + 1), li(nm->lnz), up(n + 1), ui(nm->unz);
  std::vector<double> lx(nm->lnz), ux(nm->unz);
  P_.resize(n);
  Q_.resize(n);
  if (!klu_extract(nm, sym(s_.sym_), lp.data(), li.data(), lx.data(), up.data(), ui.data(),
                   ux.data(), nullptr, nullptr, nullptr, P_.data(), Q_.data(), nullptr, nullptr, cm))
    return false;
  Lp_.assign(n + 1, 0);
  Up_.assign(n + 1, 0);
  Li_.clear(); Lx_.clear(); Ui_.clear(); Ux_.clear();
  Li_.reserve(li.size()); Lx_.reserve(li.size()); Ui_.reserve(ui.size()); Ux_.reserve(ui.size());
  dinv_.assign(n, 0.0);
  for (int j = 0; j < n; ++j) {
    for (int p = lp[j]; p < lp[j + 1]; ++p)
      if (li[p] != j) Li_.push_back(li[p]), Lx_.push_back(lx[p]);
    Lp_[j + 1] = static_cast<int>(Li_.size());
    for (int p = up[j]; p < up[j + 1]; ++p) {
      if (ui[p] == j) dinv_[j] = 1.0 / ux[p];
      else Ui_.push_back(ui[p]), Ux_.push_back(ux[p]);
    }
    Up_[j + 1] = static_cast<int>(Ui_.size());
    if (dinv_[j] == 0.0 || !std::isfinite(dinv_[j])) return false;
  }
  x_.resize(4 * static_cast<size_t>(n));
  return true;
}

// A x = b with P A Q = L U: x = Q (U \ (L \ (P b))). Right-hand sides are taken four at a
// time, side by side, so the factors are walked once for the four.
void Factor::solve(double* b, int nrhs) {
  const int n = s_.n_;
  for (; nrhs >= 4; nrhs -= 4, b += 4 * static_cast<size_t>(n)) {
    x_.resize(4 * static_cast<size_t>(n));
    double* x = x_.data();
    const double *b0 = b, *b1 = b + n, *b2 = b1 + n, *b3 = b2 + n;
    for (int i = 0; i < n; ++i) {
      const int p = P_[i];
      x[4 * i] = b0[p]; x[4 * i + 1] = b1[p]; x[4 * i + 2] = b2[p]; x[4 * i + 3] = b3[p];
    }
    for (int j = 0; j < n; ++j) {
      const double x0 = x[4 * j], x1 = x[4 * j + 1], x2 = x[4 * j + 2], x3 = x[4 * j + 3];
      if (x0 == 0.0 && x1 == 0.0 && x2 == 0.0 && x3 == 0.0) continue;
      for (int p = Lp_[j]; p < Lp_[j + 1]; ++p) {
        double* xi = x + 4 * Li_[p];
        const double l = Lx_[p];
        xi[0] -= l * x0; xi[1] -= l * x1; xi[2] -= l * x2; xi[3] -= l * x3;
      }
    }
    for (int j = n - 1; j >= 0; --j) {
      const double d = dinv_[j];
      const double x0 = x[4 * j] * d, x1 = x[4 * j + 1] * d, x2 = x[4 * j + 2] * d, x3 = x[4 * j + 3] * d;
      x[4 * j] = x0; x[4 * j + 1] = x1; x[4 * j + 2] = x2; x[4 * j + 3] = x3;
      for (int p = Up_[j]; p < Up_[j + 1]; ++p) {
        double* xi = x + 4 * Ui_[p];
        const double u = Ux_[p];
        xi[0] -= u * x0; xi[1] -= u * x1; xi[2] -= u * x2; xi[3] -= u * x3;
      }
    }
    double *c0 = b, *c1 = b + n, *c2 = c1 + n, *c3 = c2 + n;
    for (int j = 0; j < n; ++j) {
      const int q = Q_[j];
      c0[q] = x[4 * j]; c1[q] = x[4 * j + 1]; c2[q] = x[4 * j + 2]; c3[q] = x[4 * j + 3];
    }
  }
  if (x_.size() < static_cast<size_t>(n)) x_.resize(n);
  double* x = x_.data();
  for (int r = 0; r < nrhs; ++r, b += n) {
    for (int i = 0; i < n; ++i) x[i] = b[P_[i]];
    for (int j = 0; j < n; ++j) {
      const double xj = x[j];
      if (xj == 0.0) continue;
      for (int p = Lp_[j]; p < Lp_[j + 1]; ++p) x[Li_[p]] -= Lx_[p] * xj;
    }
    for (int j = n - 1; j >= 0; --j) {
      const double xj = x[j] * dinv_[j];
      x[j] = xj;
      if (xj == 0.0) continue;
      for (int p = Up_[j]; p < Up_[j + 1]; ++p) x[Ui_[p]] -= Ux_[p] * xj;
    }
    for (int j = 0; j < n; ++j) b[Q_[j]] = x[j];
  }
}

long Factor::nnz_lu() const { return num_ ? static_cast<long>(num(num_)->lnz) + num(num_)->unz : 0; }

bool dense_solve(int m, std::vector<double>& A, std::vector<double>& B, int nrhs) {
  for (int j = 0; j < m; ++j) {
    int p = j;
    for (int i = j + 1; i < m; ++i)
      if (std::fabs(A[i * m + j]) > std::fabs(A[p * m + j])) p = i;
    if (!(std::fabs(A[p * m + j]) > 1e-300)) return false;
    if (p != j) {
      for (int q = 0; q < m; ++q) std::swap(A[p * m + q], A[j * m + q]);
      for (int q = 0; q < nrhs; ++q) std::swap(B[p * nrhs + q], B[j * nrhs + q]);
    }
    for (int i = j + 1; i < m; ++i) {
      double f = A[i * m + j] / A[j * m + j];
      if (f == 0.0) continue;
      for (int q = j; q < m; ++q) A[i * m + q] -= f * A[j * m + q];
      for (int q = 0; q < nrhs; ++q) B[i * nrhs + q] -= f * B[j * nrhs + q];
    }
  }
  for (int j = m - 1; j >= 0; --j)
    for (int q = 0; q < nrhs; ++q) {
      double s = B[j * nrhs + q];
      for (int i = j + 1; i < m; ++i) s -= A[j * m + i] * B[i * nrhs + q];
      B[j * nrhs + q] = s / A[j * m + j];
    }
  return true;
}

}  // namespace kron
