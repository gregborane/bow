# BOW numerical solver and architecture audit — executive summary

Audit date: 2026-12-08. Scope: the checked-out repository under `src/bow`, `experiments`, `docs`, and `pyproject.toml`. No production source was modified.

## Finding

BOW is a small Python/SciPy prototype for one-dimensional packed-column chromatography with pore diffusion and adsorption. The live entry point is `bow.Col_Simulation.main.run()`; the supplied experiment selects kinetic model 4, Langmuir model 2, and finite-difference solver 1. The solver integrates a method-of-lines ODE with SciPy BDF. The state contains intraparticle liquid, adsorbed loading, and bulk-column concentration; the particle surface is reconstructed algebraically.

The immediate performance opportunity is numerical architecture, not a language rewrite. In a warm cProfile run (`Nz=10`, `Nr=5`, `Nt=21`, one species), BDF made 856 RHS calls and the simulation took 0.145 s. The RHS accounted for 0.091 s; the largest identifiable kernels were repeated array construction in `fields`, spherical diffusion, Langmuir Jacobian/equilibrium evaluation, dense `np.linalg.solve`, and column transport. A cold run took 0.513 s, of which approximately 0.369 s was dynamic import/SciPy import overhead. These are measured observations for this small workload, not production-scale benchmarks.

## Recommendation

1. Establish scientific tests and a clean benchmark harness first. Resolve unit/documentation inconsistencies before optimizing.
2. Keep the public orchestration, input models, isotherms, experiments, and result handling in Python.
3. Refactor the RHS into typed, contiguous numerical kernels with precomputed geometry and a compact block state. Replace per-cell dense solves with an analytically assembled local solve or a specialized small-system kernel where mathematically valid.
4. Benchmark optimized NumPy/SciPy first, then use Numba selectively for the radial/axial kernels and local nonlinear algebra. Numba is the best first compiled-kernel experiment because the hot kernels are array-based and do not require Python objects.
5. Introduce Cython only if Numba cannot deliver the needed result or if a stable C-ABI-like kernel layer is desired. Do not port the whole package.
6. Do not migrate to Go, Julia, C++, or Rust at this stage. A native backend becomes justified only after profiling a larger, validated workload shows that the BDF/RHS/Jacobian architecture—not import overhead or algorithmic inefficiency—is the limiting factor.

## Important correctness and project risks

The repository contains substantial drift. `docs/AlgorithmicLoop.md`, `InputsMethod.md`, and `PathAudit.md` describe modules and APIs not present in the current tree (`Column_Simulation`, `run_simulation`, tests, CLI, and NPZ export). The README claims many implemented isotherms/solvers that are one-line placeholders. `main.run()` supports only kinetic models 3/4 and isotherms 1/2, and does not actually enforce that the selected solver is a working numerical backend beyond checking `SpatialOperators`.

The live code also mixes SI-looking input examples with comments/documentation claiming cm units, while `CalculateAllVariables` computes SI geometry and the spatial solver uses those arrays directly. This must be resolved with an explicit units contract before validation of conservation or performance results.

The project should therefore optimize only after a reference solution, mass-balance definition, boundary-condition tests, and dimensional analysis are in place.
