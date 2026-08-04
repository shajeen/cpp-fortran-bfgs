#include "bfgs.hpp"

#include <iostream>
#include <iomanip>
#include <chrono>
#include <cmath>
#include <vector>
#include <string>
#include <cstdlib>

// Forward declarations from objective.cpp
double rosenbrock_eval(const std::vector<double>& x);

// ====================================================================
// Helper: print a vector with nice formatting.
// ====================================================================
static void print_vector(std::string_view label, const std::vector<double>& v) {
    std::cout << "  " << label << " = [";
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i > 0) std::cout << ", ";
        std::cout << std::fixed << std::setprecision(8) << v[i];
    }
    std::cout << "]\n";
}

// ====================================================================
// Verify that the solution is at the Rosenbrock global minimum:
//   x* = [1, 1, ..., 1],  f* = 0.
// ====================================================================
static bool verify_solution(const BFGSResult& result, double tol = 1e-4) {
    bool ok = true;
    for (std::size_t i = 0; i < result.x.size(); ++i) {
        if (std::abs(result.x[i] - 1.0) > tol) {
            std::cerr << "VERIFY FAIL: x[" << i << "] = " << result.x[i]
                      << " (expected 1.0, diff=" << std::abs(result.x[i] - 1.0) << ")\n";
            ok = false;
        }
    }
    if (std::abs(result.f) > tol) {
        std::cerr << "VERIFY FAIL: f = " << result.f
                  << " (expected 0.0, diff=" << std::abs(result.f) << ")\n";
        ok = false;
    }
    return ok;
}

// ====================================================================
// Benchmark: run a function repeatedly and measure elapsed time.
// ====================================================================
template <typename F>
static double benchmark(F&& fn, int trials, std::string_view label) {
    namespace chrono = std::chrono;
    using Clock = chrono::high_resolution_clock;

    // Warm-up (one call, not timed).
    fn();

    auto t0 = Clock::now();
    for (int i = 0; i < trials; ++i) {
        [[maybe_unused]] auto r = fn();
    }
    auto t1 = Clock::now();

    double total_us = static_cast<double>(
        chrono::duration_cast<chrono::microseconds>(t1 - t0).count());
    double avg_us = total_us / static_cast<double>(trials);

    std::cout << "  " << label << "\n"
              << "    Trials: " << trials
              << "  |  Total: " << std::fixed << std::setprecision(2)
              << (total_us / 1000.0) << " ms"
              << "  |  Avg/call: " << std::setprecision(3) << avg_us << " µs\n";
    return avg_us;
}

// ====================================================================
// Print debugging and inspection hints.
// ====================================================================
static void print_debugging_hints() {
    std::cout << R"(
╔══════════════════════════════════════════════════════════════════╗
║              D E B U G G I N G   H I N T S                       ║
╠══════════════════════════════════════════════════════════════════╣
║                                                                  ║
║  Inspect symbols in the binary:                                  ║
║    $ nm build/bfgs_demo | grep bfgs                              ║
║                                                                  ║
║  Inspect section headers and symbol table:                       ║
║    $ objdump -t build/bfgs_demo | grep bfgs                      ║
║    $ readelf -s build/bfgs_demo | grep bfgs                      ║
║                                                                  ║
║  Check runtime library dependencies:                              ║
║    $ ldd build/bfgs_demo                                         ║
║   → Look for libgfortran.so — if missing, the Fortran runtime    ║
║     wasn't linked.                                                ║
║                                                                  ║
║  Debug with GDB:                                                 ║
║    $ gdb ./build/bfgs_demo                                       ║
║    (gdb) break bfgs_minimize                                     ║
║    (gdb) run                                                     ║
║    (gdb) print x[0]@n       ← inspect Fortran array (1-based)    ║
║    (gdb) backtrace           ← see C++ → Fortran → C++ call stack║
║                                                                  ║
║  Common errors and their symptoms:                                ║
║  ──────────────────────────────────────────────────────────────── ║
║  undefined reference to `bfgs_minimize'                           ║
║    → Missing `extern "C"` or name mismatch.                         ║
║    → Fortran .o file not linked.                                   ║
║                                                                  ║
║  Segmentation fault (SIGSEGV) on call:                            ║
║    → Integer size mismatch (int32 vs int64).                       ║
║    → Passing value where pointer expected (or vice versa).         ║
║                                                                  ║
║  NaN in results:                                                  ║
║    → float vs double mismatch (real(4) vs real(8)).                ║
║    → Array bounds violation (Fortran 1-based vs C 0-based).       ║
║                                                                  ║
║  Wrong solution (not at minimum):                                 ║
║    → Row-major vs column-major confusion in matrix data.          ║
║    → Forgetting `.data()` — passing &vec instead of vec.data().  ║
║                                                                  ║
║  Missing libgfortran at runtime:                                  ║
║    $ ldd ./bfgs_demo | grep "not found"                           ║
║    → Install gfortran or add libgfortran to LD_LIBRARY_PATH.     ║
║                                                                  ║
╚══════════════════════════════════════════════════════════════════╝
)";
}

// ====================================================================
// MAIN
// ====================================================================
int main(int argc, char* argv[]) {
    // Parse CLI arguments.
    int    dim      = (argc > 1) ? std::atoi(argv[1]) : 2;
    double grad_tol = (argc > 2) ? std::atof(argv[2]) : 1e-6;
    int    max_iter = (argc > 3) ? std::atoi(argv[3]) : 1000;

    if (dim < 2) dim = 2;

    // ---- Section 1: Description -----------------------------------
    std::cout << R"(
╔══════════════════════════════════════════════════════════════════╗
║  C++ ↔ Fortran BFGS Interoperability Demo                       ║
║                                                                  ║
║  Optimising the N-dimensional Rosenbrock function using          ║
║  a Fortran BFGS solver called from C++ via ISO_C_BINDING.       ║
║                                                                  ║
║  Call flow:                                                      ║
║    main.cpp (C++)                                                ║
║      └── run_bfgs() [wrapper.cpp]                                ║
║            └── bfgs_minimize() [fortran/bfgs.f90]                ║
║                  ├── line_search() [fortran/line_search.f90]     ║
║                  │     └── callback ──▶ rosenbrock() [C++]      ║
║                  └── BFGS update  [fortran/linalg.f90]           ║
╚══════════════════════════════════════════════════════════════════╝
)";

    std::cout << "Configuration:\n"
              << "  Dimension  : " << dim << "\n"
              << "  grad_tol   : " << std::scientific << grad_tol << "\n"
              << "  max_iter   : " << max_iter << "\n\n";

    // ---- Section 2: Initial guess --------------------------------
    // Classic Rosenbrock starting point: [-1.2, 0.7, -1.2, 0.7, ...]
    std::vector<double> x0(dim);
    for (int i = 0; i < dim; ++i) {
        x0[i] = (i % 2 == 0) ? -1.2 : 0.7;
    }

    std::cout << "Initial guess:\n";
    print_vector("x0", x0);
    std::cout << "  f(x0)      = " << std::scientific << rosenbrock_eval(x0) << "\n\n";

    // ---- Section 3: Run Fortran BFGS ------------------------------
    std::cout << "─── Running Fortran BFGS ───\n\n";

    BFGSResult result = run_bfgs(x0, grad_tol, max_iter);

    std::cout << "\n─── Fortran BFGS Result ───\n";
    print_vector("x*", result.x);
    std::cout << "  f(x*)      = " << std::scientific << result.f << "\n";
    std::cout << "  Iterations = " << result.iterations << "\n";
    std::cout << "  Converged  = " << (result.converged ? "YES" : "NO") << "\n\n";

    // ---- Section 4: Verify solution -------------------------------
    bool ok = verify_solution(result);
    std::cout << "Verification: " << (ok ? "PASSED ✓" : "FAILED ✗") << "\n\n";

    // ---- Section 5: Benchmark -------------------------------------
    std::cout << "─── Performance Benchmark ───\n\n";

    int bench_trials = 500;
    if (dim > 10) bench_trials = 100;  // larger problems take longer

    std::cout << "  Problem: " << dim << "-D Rosenbrock, "
              << bench_trials << " trials\n\n";

    double avg_fortran = benchmark(
        [&] { return run_bfgs(x0, grad_tol, max_iter, false); },
        bench_trials, "Fortran BFGS (via C++ interop)");

    double avg_native = benchmark(
        [&] { return native_bfgs(x0, grad_tol, max_iter); },
        bench_trials, "Native C++ BFGS");

    double overhead_pct = (avg_native > 0.0)
        ? ((avg_fortran - avg_native) / avg_native) * 100.0
        : 0.0;

    std::cout << "\n  Interop overhead: "
              << std::fixed << std::setprecision(1) << overhead_pct << "%\n";

    if (std::abs(overhead_pct) < 5.0) {
        std::cout << "  ✓ Overhead is negligible (< 5%).  The dominant cost\n"
                  << "    is objective function evaluation, not the ABI boundary.\n";
    } else {
        std::cout << "  ⚠ Measurable overhead — check if debug builds or\n"
                  << "    suboptimal compilation flags are in use.\n";
    }

    // ---- Section 6: Symbol inspection guide -----------------------
    std::cout << R"(
─── Symbol Verification ───

  To inspect the linker symbol for bfgs_minimize:

    $ nm build/bfgs_demo | grep bfgs_minimize

  You should see a 'T' symbol (text/code section) named exactly
  "bfgs_minimize" — no underscore prefix, no suffix, no C++ mangling.
  This confirms that BOTH:

    1. The Fortran module uses `bind(c, name="bfgs_minimize")` to
       suppress Fortran name mangling.
    2. The C++ header wraps the declaration in `extern "C" { }` to
       suppress C++ name mangling.

  Without either one, the symbol names won't match and the linker
  will emit: `undefined reference to 'bfgs_minimize'`.

  Example output:
    0000000000004a20 T bfgs_minimize
      ↑                ↑            ↑
      address          T = text     exact symbol name

  If you see "bfgs_minimize_" (trailing underscore), the Fortran
  compiler is adding its own mangling — missing `bind(c)`.
)";

    // ---- Section 7: Debugging hints -------------------------------
    print_debugging_hints();

    return ok ? 0 : 1;
}
