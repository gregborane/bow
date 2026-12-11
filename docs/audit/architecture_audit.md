# Architecture audit

## Verified execution flow

```text
experiments/VarInputs.py
  -> StoreInput / AddSpecies / CalculateAllVariables
  -> ErrorDetection.ValidateAll
  -> main.run
       -> selected("kinetics", KineticModel)
       -> selected("isotherms", IsothermModel)
       -> selected("solvers", SolverModel)
       -> Langmuir.Isotherm(K, qm)
       -> SpatialOperators(z, r)
       -> kinetics.Model(inputs, iso, space).simulate()
            -> PoreModel.__init__ (species vectors, profiles, shapes)
            -> sparsity() [L100-116]
            -> solve_ivp(... method="BDF", jac_sparsity=pattern)
                 -> rhs -> fields -> boundary_value
                    -> isotherm q_eq/loading_jacobian or adsorption
                    -> particle_interior/radial_diffusion
                    -> column_transport
            -> fields for each requested output
       -> save_simulation_outputs -> CSV
       -> prepare_table -> returned outlet table
```

Primary references: `src/bow/Col_Simulation/main.py:45-112`, `kinetics/3_PoreDiffusion_ceq_Framework.py:18-140`, `kinetics/4_PoreDiffusion_qeq_Framework.py:1-23`, `solvers/1_finite_difference_method.py:11-83`, and `isotherms/2_langmuir.py:10-88`.

## Responsibilities and data layout

`StoreInput` owns mutable shared inputs, derived geometry/time/grid values, and ordered species dictionaries (`inputs/CalculateAllVariables.py:40-356`). Species are Python dataclasses; numerical state is NumPy float64. `PoreModel` stores arrays with species-last layout: particle liquid `(Nz, Nr-1, Nc)`, loading `(Nz, Nr, Nc)` unless binding-equilibrium mode removes loading state, and bulk liquid `(Nz, Nc)`. `pack` concatenates C-order flattened blocks (`kinetics/3...:55-64`).

This is a reasonable prototype boundary: physics selection is Python-level, while the RHS is a numerical kernel. The current coupling is tighter than the intended catalogue: `main.run` constructs a specific `Isotherm` class for IDs 1/2, requires kinetic IDs 3/4, and imports modules by numeric filename prefix (`main.py:59-70`). There is no stable abstract interface for model state, Jacobian, units, or conservation diagnostics.

## Call graph and likely native boundary

Keep in Python: input validation, model registration, parameter estimation orchestration, experiment files, output, plotting, and model classes. Candidate kernel boundary: a pure function receiving contiguous arrays and scalar parameters and returning preallocated derivative arrays. The first candidates are `SpatialOperators.radial_diffusion`, `particle_interior`, `column_transport`, Langmuir algebra, and state unpack/reconstruction. `PoreModel.rhs` should remain orchestration until its contract is stabilized.

Do not compile `StoreInput`, dynamic module discovery, `RegularGridInterpolator`, or the complete `solve_ivp` call. SciPy owns the time integrator and its callback remains a Python boundary unless a future solver is intentionally replaced.

## Architecture discrepancies

The actual tree is `src/bow/...`, whereas several docs refer to `Column_Simulation/...`; docs also refer to tests and APIs absent from the checkout. Placeholder files contain only a comment or docstring: kinetic models 1, 2, 5, 6; isotherms 3-13; spatial solvers 2-4. The README table marks many of these as implemented. `Optimization/main.py` is empty. These are capability/documentation issues, not performance issues.
