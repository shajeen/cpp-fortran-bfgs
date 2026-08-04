// ====================================================================
//  Interoperability wrapper and native C++ BFGS benchmark.
//
//  Wrapper — bridges C++ standard library types to the raw C ABI:
//    std::vector<double>  ←→  double* (contiguous heap memory)
//    BFGSResult           ←→  scattered output scalars (f, iter, etc.)
//
//  Native BFGS — a pure C++20 implementation of the BFGS algorithm
//  used only for timing comparison to demonstrate that interop
//  overhead is negligible.
// ====================================================================

#include "bfgs.hpp"

#include <cmath>
#include <algorithm>
#include <numeric>
#include <cstring>
#include <stdexcept>

// ------------------------------------------------------------------
// C++ convenience wrapper around the Fortran BFGS.
//
// This function:
//  1. Extracts the raw pointer from std::vector (no copy).
//  2. Calls `bfgs_minimize` from Fortran.
//  3. Copies the result back into a BFGSResult struct.
//
// MEMORY LAYOUT:
//
//   std::vector<double> x0 (C++ heap)
//   │ .data() → [x0, x1, ..., xn-1]  (contiguous double array)
//   │
//   └── bfgs_minimize(n, x0.data(), ...)
//       │
//       │ Fortran side: x(1:n) — maps to SAME memory, no copy.
//       │   x(1) = x0[0], x(2) = x0[1], ..., x(n) = x0[n-1]
//       │
//       │ The Fortran compiler sees this as a Fortran array.
//       │ The C++ compiler sees it as a C array.
//       │ They are the SAME block of heap memory.
//       │
//       └── callback(n, x, &f, grad)  →  rosenbrock() in C++
//           (same x pointer, round-trip with zero copies)
//
// ====================================================================
BFGSResult run_bfgs(const std::vector<double>& x0,
                    double grad_tol,
                    int    max_iter,
                    bool   verbose) {
    if (x0.empty()) {
        throw std::invalid_argument("run_bfgs: x0 must not be empty");
    }

    int n = static_cast<int>(x0.size());

    std::vector<double> x(x0.begin(), x0.end());
    double f_out = 0.0;
    int iter = 0;
    int converged = 0;

    bfgs_minimize(
        n,
        x.data(),
        &f_out,
        grad_tol,
        max_iter,
        &iter,
        &converged,
        verbose ? 1 : 0,
        rosenbrock
    );

    return BFGSResult{
        .x          = std::move(x),
        .f          = f_out,
        .iterations = iter,
        .converged  = (converged != 0)
    };
}

// ====================================================================
// Native C++ BFGS implementation (for benchmarking only).
//
// This is a straightforward dense BFGS — same algorithm as the
// Fortran version, but written idiomatically in C++20 with
// std::vector and range-based loops.
//
// The benchmarking in main.cpp repeatedly calls both this and
// run_bfgs() to measure the interop overhead.
// ====================================================================

namespace {

// Inline BLAS-1 operations used by the native BFGS.
// These are here so the native BFGS is self-contained for benchmarking.

double cpp_dot(int n, const double* x, const double* y) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += x[i] * y[i];
    return s;
}

double cpp_nrm2(int n, const double* x) {
    return std::sqrt(cpp_dot(n, x, x));
}

void cpp_axpy(int n, double alpha, const double* x, double* y) {
    for (int i = 0; i < n; ++i) y[i] += alpha * x[i];
}

void cpp_scal(int n, double alpha, double* x) {
    for (int i = 0; i < n; ++i) x[i] *= alpha;
}

void cpp_copy(int n, const double* src, double* dst) {
    std::memcpy(dst, src, static_cast<std::size_t>(n) * sizeof(double));
}

// Matrix-vector multiply: y = H * x
// H is n×n stored row-major (C++ convention).
void cpp_matvec(int n, const double* H, const double* x, double* y) {
    std::memset(y, 0, static_cast<std::size_t>(n) * sizeof(double));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            y[i] += H[i * n + j] * x[j];
        }
    }
}

// BFGS inverse-Hessian update (row-major).
// H ← (I - rho*s*y^T) * H * (I - rho*y*s^T) + rho*s*s^T
void cpp_bfgs_update(int n, double rho, const double* s, const double* y,
                     double* H) {
    // Hy = H * y
    std::vector<double> Hy(n);
    cpp_matvec(n, H, y, Hy.data());

    double yHy = cpp_dot(n, y, Hy.data());

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            H[i * n + j] = H[i * n + j]
                - rho * Hy[i] * s[j]
                - rho * s[i] * Hy[j]
                + rho * (1.0 + rho * yHy) * s[i] * s[j];
        }
    }
}

// Backtracking Armijo line search.
double cpp_linesearch(int n, const double* x, double f,
                      const double* grad, const double* p,
                      int max_bt = 30, double c1 = 1e-4) {

    double dphi0 = cpp_dot(n, grad, p);
    if (dphi0 >= 0.0) return 0.0;  // not a descent direction

    double alpha = 1.0;
    for (int bt = 0; bt < max_bt; ++bt) {
        std::vector<double> x_new(n);
        cpp_copy(n, x, x_new.data());
        cpp_axpy(n, alpha, p, x_new.data());

        double f_new = rosenbrock_eval(x_new);  // value only, skip grad

        if (f_new <= f + c1 * alpha * dphi0) {
            return alpha;
        }
        alpha *= 0.5;
    }
    return alpha;
}

}  // anonymous namespace

// ------------------------------------------------------------------
// native_bfgs — pure C++ BFGS for benchmarking.
//
// Uses the same Rosenbrock objective but evaluates it in-process
// (no Fortran call, no callback across an ABI boundary).
// This lets us measure the interop overhead by comparing timings.
// ------------------------------------------------------------------
BFGSResult native_bfgs(const std::vector<double>& x0,
                       double grad_tol,
                       int    max_iter) {
    if (x0.empty()) {
        throw std::invalid_argument("native_bfgs: x0 must not be empty");
    }

    int n = static_cast<int>(x0.size());
    std::vector<double> x(x0);          // current point
    std::vector<double> grad(n);        // gradient
    std::vector<double> x_new(n);       // trial point
    std::vector<double> grad_new(n);    // gradient at trial
    std::vector<double> s(n), y(n);     // BFGS step/gradient diffs
    std::vector<double> p(n);           // search direction
    std::vector<double> H(n * n, 0.0);  // inverse Hessian (row-major)

    // Initial evaluation.
    double f_val = 0.0;
    {
        rosenbrock(n, x.data(), &f_val, grad.data());
    }
    double g_norm = cpp_nrm2(n, grad.data());

    // Initial inverse Hessian = identity.
    for (int i = 0; i < n; ++i) H[i * n + i] = 1.0;

    int iter = 0;
    bool converged = false;

    for (iter = 0; iter < max_iter; ++iter) {
        if (g_norm < grad_tol) {
            converged = true;
            break;
        }

        // p = -H * grad
        cpp_matvec(n, H.data(), grad.data(), p.data());
        cpp_scal(n, -1.0, p.data());

        // Line search.
        double alpha = cpp_linesearch(n, x.data(), f_val, grad.data(), p.data());

        // x_new = x + alpha * p
        cpp_copy(n, x.data(), x_new.data());
        cpp_axpy(n, alpha, p.data(), x_new.data());

        // Evaluate at new point.
        rosenbrock(n, x_new.data(), &f_val, grad_new.data());

        // s = x_new - x, y = grad_new - grad
        cpp_copy(n, x_new.data(), s.data());
        cpp_axpy(n, -1.0, x.data(), s.data());
        cpp_copy(n, grad_new.data(), y.data());
        cpp_axpy(n, -1.0, grad.data(), y.data());

        double sy = cpp_dot(n, s.data(), y.data());
        if (std::abs(sy) > 1e-12) {
            double rho = 1.0 / sy;
            cpp_bfgs_update(n, rho, s.data(), y.data(), H.data());
        }

        // Advance.
        x.swap(x_new);
        grad.swap(grad_new);
        g_norm = cpp_nrm2(n, grad.data());
    }

    return BFGSResult{
        .x          = std::move(x),
        .f          = f_val,
        .iterations = iter,
        .converged  = converged
    };
}
