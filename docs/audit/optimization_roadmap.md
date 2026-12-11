# Optimization roadmap and target architecture

## Priorities

| Priority | Location | Change | Rationale / risk |
|---|---|---|---|
| P0 | `CalculateAllVariables.py`, docs | Declare one unit system and add dimensional/range checks | Current documentation and live formulas conflict; optimization before this risks accelerating wrong physics. |
| P0 | whole live path | Add reference tests: Langmuir Jacobian, boundary flux, radial conservation, pulse switch, mass balance, grid refinement | No scientific regression net exists. Low implementation cost, high correctness value. |
| P1 | `main.py:59-70` | Replace numeric filename discovery with explicit registry while preserving IDs | Avoid ambiguous dispatch and make backend contracts inspectable. |
| P1 | `PoreModel.rhs`, `fields`, solver methods | Precompute geometry/coefficients; use reusable work arrays; reduce `concatenate`, `diff`, and repeated validation | Directly targets measured allocation/RHS costs. Medium risk; compare derivative bitwise/tolerance-wise. |
| P1 | `PoreModel.sparsity` | Build and cache verified sparsity once; add analytical Jacobian or structured local Jacobian where practical | Reduces BDF finite-difference work. High mathematical review requirement. |
| P1 | equilibrium mode `rhs:87-91` | Derive and benchmark batched/local storage solve | Repeated dense `np.linalg.solve` is measurable. Preserve competitive coupling exactly. |
| P2 | spatial kernels | Numba versions of radial/axial kernels behind a backend flag | Likely speedup for larger grids; benchmark warm/cold and verify derivatives. |
| P2 | repeated simulations | Keep imports/model objects alive; parallelize independent parameter evaluations at process level | Cold import is a measured cost; do not parallelize one RHS blindly. |
| P3 | stable kernel API | Optional Cython implementation of the same pure-array contract | Use if Numba is insufficient or compiled distribution is required. |
| P4 | native solver | C++/SUNDIALS or equivalent only after scaling evidence and a locked model specification | Highest effort and scientific divergence risk. |

## Target architecture

```text
Python API/configuration
  -> validated physical model + explicit units
  -> model registry (isotherm, kinetics, spatial discretization)
  -> state layout / compiled-array contract
  -> RHS + Jacobian/sparsity backend
  -> SciPy BDF initially; optional native integrator later
  -> diagnostics (mass, positivity, error, counters)
  -> results / optimization / plotting
```

Use immutable validated parameter objects, a named `StateLayout`, and model interfaces such as `equilibrium(c, env)`, `equilibrium_jacobian(c, env)`, `assemble_rhs(state, work)`, and `jacobian_sparsity()`. Keep interchangeable backends only at the numerical-kernel boundary; do not create a backend abstraction for every Python class.

## Final decision

BOW should remain Python-first. Numba may be sufficient for the first performance target, but this cannot be claimed until larger-grid benchmarks exist. Cython is worth introducing only as a measured fallback for stable kernels. Compile radial diffusion, axial conservative transport, equilibrium algebra, and packing—not input/configuration or the entire solver. C++ or Rust offers no demonstrated substantial benefit today. Julia is not a better migration target for the existing project, and Go is not justified. Numerical correctness, units, sparsity/Jacobian design, and allocation reduction take precedence over language migration.

The production-grade path is a tested Python scientific interface with a small optional compiled kernel layer and a clear route to a native integrator only if future evidence requires it.
