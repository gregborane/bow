# Technology comparison

| Option | Assessment for BOW now |
|---|---|
| Python + NumPy/SciPy | Required for orchestration and currently adequate for the prototype. Highest immediate return from preallocation, explicit Jacobian/sparsity, and solver/API cleanup. |
| Numba | Best first kernel experiment. Radial flux, axial transport, Langmuir algebra, and packing can be expressed over typed arrays. Keep SciPy BDF and Python model selection outside JIT. Compilation overhead and unsupported Python objects are manageable. |
| Cython | Viable for typed memoryviews and `nogil` loops, especially if a stable low-level ABI and OpenMP are required. More build/package maintenance than Numba; use only for proven hot kernels. |
| C++/pybind11 or nanobind | Strong long-term option for a mature native solver, Eigen/SUNDIALS, sparse Jacobians, and parallelism. Currently premature: it would duplicate an unverified model and add platform/build complexity. |
| Rust/PyO3/Maturin | Excellent safety and packaging story, but less direct scientific ecosystem leverage than C++/SciPy/SUNDIALS. No evidence that safety or concurrency is the current bottleneck. |
| Julia/SciML | Technically attractive for a greenfield stiff scientific solver and AD. It creates a second language/runtime/deployment path and does not solve the current units, tests, or model-contract problems. Not a migration recommendation. |
| Go | Good deployment language but weak fit for SciPy-like stiff integration and scientific model experimentation. README’s proposed Go port is not supported by evidence. |
| Fortran/other | Could be excellent numerical kernels, but adds a language/toolchain without a demonstrated need. |

The evidence supports a staged Python → optimized NumPy → Numba path. Cython is a contingency, not a default. A C++/Rust backend should be considered only after a validated benchmark demonstrates that the selected Python-compatible solver or kernel architecture has reached its limit.

CADET is a useful architectural reference, not a direct implementation target. CADET documents a modular model system with high-performance C++ core, stiff time integration, sparse Jacobian techniques, and Python interfaces through CADET-Process/CADET bindings. Relevant lessons are separation of model configuration from numerical core, explicit state/layout contracts, sparse linear algebra, and optimization as a client of the simulator. BOW should adopt those boundaries incrementally without reproducing CADET’s full feature surface.

References:

- CADET documentation: https://cadet.github.io/master/
- CADET source: https://github.com/cadet/CADET-core
- CADET-Process: https://cadet-process.readthedocs.io/
- SciPy `solve_ivp`: https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html
- Numba: https://numba.readthedocs.io/
- Cython: https://cython.readthedocs.io/
- SUNDIALS: https://computing.llnl.gov/projects/sundials
