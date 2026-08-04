// ====================================================================
//  C++ implementation of the Rosenbrock function and its gradient.
//
//  This file provides:
//    1. `rosenbrock()` — the C-linkage callback called by Fortran BFGS.
//    2. `rosenbrock_eval()` — standalone C++ function for verification.
//
//  The Rosenbrock function (generalised to N dimensions):
//    f(x) = Σ_{i=1}^{n-1} [ (1 - x_i)^2 + 100 (x_{i+1} - x_i^2)^2 ]
//
//  Global minimum: f(1, 1, ..., 1) = 0.
//
//  INTEROPERABILITY NOTES:
//  - This function is declared `extern "C"` so Fortran can call it
//    via a C function pointer (type(c_funptr)).
//  - Array indexing is 0-based (C convention).  Fortran passes a
//    pointer to contiguous memory, and we access x[0]..x[n-1].
//  - The Fortran side indexes 1..n, but since both sides share the
//    same memory block, element i maps correctly: x_fortran(i) = x_c[i-1].
// ====================================================================

#include <vector>
#include <cmath>
#include <cstddef>

extern "C" {

// ------------------------------------------------------------------
// C-linkage Rosenbrock function + gradient.
//
// Called by Fortran's BFGS loop via a C function pointer.
//
// Parameters:
//   n     — dimension (passed by value from Fortran)
//   x     — point at which to evaluate (array of n doubles)
//   f_out — [output] objective value
//   grad  — [output] gradient vector (array of n doubles)
//
// The gradient ∂f/∂x_i:
//   For i = 0 (first element):
//     ∂f/∂x_0 = -2(1-x_0) - 400 x_0 (x_1 - x_0^2)
//   For i = 1..n-2 (interior):
//     ∂f/∂x_i = -2(1-x_i) + 200(x_i - x_{i-1}^2) - 400 x_i (x_{i+1} - x_i^2)
//   For i = n-1 (last element):
//     ∂f/∂x_{n-1} = 200 (x_{n-1} - x_{n-2}^2)
// ------------------------------------------------------------------
void rosenbrock(int n, const double* x, double* f_out, double* grad) {
    // Evaluate function value.
    double f = 0.0;
    for (int i = 0; i < n - 1; ++i) {
        double t1 = 1.0 - x[i];
        double t2 = x[i + 1] - x[i] * x[i];
        f += t1 * t1 + 100.0 * t2 * t2;
    }
    *f_out = f;

    // Evaluate gradient (analytical).
    for (int i = 0; i < n; ++i) {
        grad[i] = 0.0;
    }

    if (n >= 1) {
        grad[0] = -2.0 * (1.0 - x[0])
                  - 400.0 * x[0] * (x[1] - x[0] * x[0]);
    }

    for (int i = 1; i < n - 1; ++i) {
        grad[i] = -2.0 * (1.0 - x[i])
                  + 200.0 * (x[i] - x[i - 1] * x[i - 1])
                  - 400.0 * x[i] * (x[i + 1] - x[i] * x[i]);
    }

    if (n >= 2) {
        grad[n - 1] = 200.0 * (x[n - 1] - x[n - 2] * x[n - 2]);
    }
}

}  // extern "C"

// ------------------------------------------------------------------
// Standalone C++ evaluation for verification.
// ------------------------------------------------------------------
double rosenbrock_eval(const std::vector<double>& x) {
    int n = static_cast<int>(x.size());
    double f = 0.0;
    for (int i = 0; i < n - 1; ++i) {
        double t1 = 1.0 - x[i];
        double t2 = x[i + 1] - x[i] * x[i];
        f += t1 * t1 + 100.0 * t2 * t2;
    }
    return f;
}
