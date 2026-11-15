// The sparse LU: KLU (SuiteSparse) orders and factorises; the triangular solves are Kron's own.
//
// Symbolic: the fill-reducing ordering of one sparsity pattern, found once and shared
//           (read-only) by every thread.
// Factor:   numeric factors of one matrix on that pattern, P A Q = L U, kept as plain
//           compressed columns. Solves skip the columns where the right-hand side is still
//           zero, so a unit vector costs little on the way down. One Factor per thread.
#pragma once
#include <vector>

namespace kron {

class Symbolic {
 public:
  Symbolic(int n, const std::vector<int>& Ap, const std::vector<int>& Ai);
  ~Symbolic();
  Symbolic(const Symbolic&) = delete;
  Symbolic& operator=(const Symbolic&) = delete;
  int n() const { return n_; }

 private:
  friend class Factor;
  int n_;
  const std::vector<int>& Ap_;
  const std::vector<int>& Ai_;
  void* sym_ = nullptr;                  // klu_symbolic
};

class Factor {
 public:
  explicit Factor(const Symbolic& s);
  ~Factor();
  Factor(const Factor&) = delete;
  Factor& operator=(const Factor&) = delete;

  // Factorise with partial pivoting. False when the matrix is singular.
  bool factor(const double* Ax);
  // New values, the pivot order of the last factor(): faster, no pivoting. False when a pivot
  // is zero or the result is badly conditioned (then call factor()).
  bool refactor(const double* Ax);
  // Solve in place; b holds nrhs right-hand sides of length n, one after another.
  void solve(double* b, int nrhs = 1);
  bool ready() const { return num_ != nullptr; }
  long nnz_lu() const;

 private:
  bool extract();
  const Symbolic& s_;
  void* common_;                         // klu_common
  void* num_ = nullptr;                  // klu_numeric
  // L without its unit diagonal, U without its diagonal (dinv_ holds 1 / U_jj), both by columns
  std::vector<int> Lp_, Li_, Up_, Ui_, P_, Q_;
  std::vector<double> Lx_, Ux_, dinv_, x_;
};

// Solve the dense m x m system A X = B in place (B: m x nrhs, row-major), by Gaussian
// elimination with partial pivoting. False when A is singular.
bool dense_solve(int m, std::vector<double>& A, std::vector<double>& B, int nrhs);

}  // namespace kron
