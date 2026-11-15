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
  return num_ != nullptr;
}

bool Factor::refactor(const double* Ax) {
  auto* cm = static_cast<klu_common*>(common_);
  if (!num_) return factor(Ax);
  int ok = klu_refactor(const_cast<int*>(s_.Ap_.data()), const_cast<int*>(s_.Ai_.data()),
                        const_cast<double*>(Ax), sym(s_.sym_), num(num_), cm);
  if (!ok || cm->status != KLU_OK) return false;
  klu_rcond(sym(s_.sym_), num(num_), cm);
  return cm->rcond > 1e-13;
}

void Factor::solve(double* b, int nrhs) {
  klu_solve(sym(s_.sym_), num(num_), s_.n_, nrhs, b, static_cast<klu_common*>(common_));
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
