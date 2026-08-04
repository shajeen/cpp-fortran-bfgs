#pragma once

// ====================================================================
//  C++ ↔ Fortran BFGS interoperability header.
//
//  This header declares the interface between C++ and the Fortran
//  BFGS implementation.  Every detail here must match the Fortran
//  side exactly — a one-byte mismatch means subtle data corruption
//  or a segfault.
//
//  ABI CONTRACT (must match Fortran EXACTLY):
//
//    Fortran                                  C++
//    ───────────────────────────────────────────────────────────
//    integer(c_int), value       ↔  int       (4 bytes, signed)
//    real(c_double), intent(in)  ↔  const double*
//    real(c_double), intent(out) ↔  double*
//    real(c_double), value       ↔  double    (8 bytes)
//    type(c_funptr), value       ↔  void(*)(int, const double*,
//                                           double*, double*)
//
//  `bind(c)` disables Fortran name mangling, so the linker symbol
//  is literally "bfgs_minimize" — no trailing underscore, no
//  module prefix.  This is matched by `extern "C"` on the C++ side
//  which also disables C++ name mangling.
//
//  Without both sides agreeing on name mangling, you get:
//    undefined reference to `bfgs_minimize'
//  because the C++ compiler is looking for a C-linkage symbol
//  but the Fortran compiler emitted a different name.
// ====================================================================

#include <vector>

extern "C" {

// ------------------------------------------------------------------
// bfgs_minimize — the Fortran BFGS optimizer.
//
// PARAMETERS:
//   n          [in]      Dimension of the problem.
//   x0         [inout]   Array of length n. Entry: guess, Exit: solver.
//   f_out      [out]     Final objective value.
//   grad_tol   [in]      Convergence tolerance on ||grad||.
//   max_iter   [in]      Maximum allowed iterations.
//   iter       [out]     Iterations performed.
//   converged  [out]     1 = converged, 0 = did not converge.
//   verbose    [in]      1 = print iteration output, 0 = silent.
//   fcn        [in]      Function pointer to objective callback.
//
// CALLBACK SIGNATURE:
//   void fcn(int n, const double* x, double* f, double* grad)
//
//   The callback is called from inside Fortran's BFGS loop.
//   The array `x` shares memory with the C++ caller's buffer
//   — no copy occurs at the interop boundary.
//
// SCALAR VALUE vs REFERENCE RULES:
//   Fortran scalars with the `value` attribute AND `bind(c)`
//   are passed by VALUE from C:
//     integer(c_int), value          →  int          (value)
//     real(c_double), value          →  double       (value)
//
//   Fortran scalars WITHOUT `value` are passed by REFERENCE
//   (classic Fortran behavior):
//     integer(c_int), intent(out)    →  int*         (pointer)
//     real(c_double), intent(inout)  →  double*      (pointer)
//
//   type(c_funptr), value            →  void(*)()    (value)
// ------------------------------------------------------------------
void bfgs_minimize(
    int          n,
    double*      x0,
    double*      f_out,
    double       grad_tol,
    int          max_iter,
    int*         iter,
    int*         converged,
    int          verbose,
    void (*fcn)(int, const double*, double*, double*)
);

// Rosenbrock callback — called by Fortran BFGS via function pointer.
void rosenbrock(int n, const double* x, double* f_out, double* grad);

}  // extern "C"

// Forward declaration of the C++ helper from objective.cpp.
double rosenbrock_eval(const std::vector<double>& x);

// ====================================================================
// C++ convenience layer.
// ====================================================================

/// Result returned by the BFGS minimizer.
struct BFGSResult {
    std::vector<double> x;   ///< minimizer
    double              f;   ///< f(x*) — objective at minimizer
    int                 iterations;
    bool                converged;
};

/// Run the Fortran BFGS optimizer from C++.
BFGSResult run_bfgs(const std::vector<double>& x0,
                    double grad_tol = 1e-6,
                    int    max_iter = 1000,
                    bool   verbose = true);

/// Native C++ BFGS for benchmarking.
BFGSResult native_bfgs(const std::vector<double>& x0,
                       double grad_tol = 1e-6,
                       int    max_iter = 1000);
