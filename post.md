I built a C++ application that calls a Fortran BFGS optimizer to minimize the Rosenbrock function. Sounds niche, but the interoperability patterns are used everywhere in scientific computing.

The problem: most numerical libraries in HPC are written in Fortran. Lapack, BLAS, ScaLAPACK, ARPACK — all Fortran. But modern tooling and application code is C++. Getting these two to talk to each other correctly requires understanding a few things that aren't obvious if you've only worked in one language.

Here's what I learned building this:

Name mangling is the first thing that breaks. C++ compilers encode the full function signature into the symbol name. Fortran compilers append underscores or add module prefixes. Both sides need to agree on the exact symbol. `extern "C"` on the C++ side and `bind(c, name="bfgs_minimize")` on the Fortran side tell both compilers to leave the name alone. `nm` on the binary confirms whether you got it right.

Pass-by-reference is the Fortran default. Classic Fortran passes everything as a pointer, including scalar literals. But with ISO_C_BINDING, you can use the `value` attribute to make scalars pass by value, matching what C expects. Getting this wrong doesn't crash — it silently corrupts every subsequent argument because Fortran reads the wrong number of bytes.

Row-major vs column-major causes the nastiest bugs. A 2x3 matrix looks the same on paper whether you're writing C++ or Fortran, but they store it in opposite order in memory. Pass a C++ matrix to Fortran without transposing and every element lands in the wrong position. The fix in this project was simple: only pass 1D vectors across the boundary. The BFGS inverse Hessian matrix stays entirely inside Fortran where its column-major layout is natural.

The performance surprised me. I expected some overhead from crossing the language boundary, but the Fortran BFGS was actually slightly faster than the native C++ version. The objective function evaluation dominates the runtime either way, and since both sides use the same C calling convention on x86-64, there's no thunk or adapter cost. The memory is shared — `std::vector<double>::data()` points to contiguous heap memory, and Fortran sees the exact same bytes through its array descriptor.

If you work with legacy numerical code, the full project is on GitHub with a detailed README covering all of this: symbol inspection with nm and readelf, GDB debugging across the language boundary, common mistakes and their symptoms, ABI compatibility tables, and a complete process memory diagram showing exactly where data lives during a C++ to Fortran call.

The key takeaway: modern ISO_C_BINDING makes this almost painless. No compiler flags, no guesswork about underscores, no hidden string length arguments. Just explicit types and explicit linkage on both sides.
