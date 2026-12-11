# Performance audit

## Reproducible baseline

Environment observed: Python 3.13, NumPy/SciPy installed from the active environment; repository source imported with `sys.path.insert(0, "src")`. Workload: one species, `Nz=10`, `Nr=5`, `Nt=21`, `KineticModel=4`, `IsothermModel=2`, `SolverModel=1`, pulse input, `binding_equilibrium=True`, based on the supplied parameter values but with `CVfinal=10` for a short repeatable run. Output was redirected to `/tmp`; no production output was used.

Measured wall times:

| condition | time |
|---|---:|
| cold process/import + simulation | 0.513 s |
| warm second simulation in same process | 0.145 s |
| BDF RHS calls | 856 |
| BDF accepted/internal steps shown by profile | 414 |
| profile function calls | 176,975 |

The cold profile attributed about 0.369 s to dynamic imports, including SciPy integration imports. The warm cProfile top-level costs were `simulate` 0.143 s, `solve_ivp` 0.139 s, and `rhs` 0.091 s. Within the RHS, measured cumulative times included `fields` 0.027 s, `particle_interior` 0.018 s, `radial_diffusion` 0.014 s, Langmuir `loading_jacobian` 0.013 s, `q_eq` 0.012 s, `np.linalg.solve` 0.012 s, and `column_transport` 0.011 s. These overlap through call nesting and must not be summed as independent totals.

## Interpretation

For this workload the dominant warm cost is BDF/RHS evaluation, not Python import. The RHS calls NumPy kernels, so interpreter overhead is mixed with native NumPy/SciPy work. The profile does not justify a C++/Rust rewrite: the measured problem is tiny and no large-grid scaling data exists. The profile does justify reducing allocations and specializing local algebra. The cold-start result argues for caching imports or a long-lived process for repeated parameter estimation, but not for compiling the solver.

## Missing measurements

No reliable peak-memory, CPU-utilization, allocation-frequency, multi-species, grid-scaling, duration-scaling, optimization-loop, Numba, or Cython measurements were possible from the current repository because there is no benchmark harness, optimization implementation, test suite, or Numba/Cython dependency. The requested original full experiment was also not used because importing its module executes a simulation and writes `run_1` at module scope. Those gaps are recorded rather than filled with estimates.

## Benchmark plan

Create an isolated benchmark with warmed imports, repeated runs, fixed tolerances, fixed output disabled, and grids such as `(Nz,Nr,Nc)=(20,5,1),(40,10,1),(80,15,2)`. Record wall time, RHS count, solver status, max RSS, and outlet/mass errors. Benchmark baseline NumPy, allocation-reduced NumPy, Numba kernels, and Cython kernels separately; report cold compilation/import time and warm time. Use identical states and compare derivative arrays before comparing full trajectories.
