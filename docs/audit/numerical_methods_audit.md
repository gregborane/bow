# Numerical methods audit

## Implemented method

The live pore model is a method-of-lines discretization integrated by SciPy `solve_ivp(method="BDF", rtol=1e-6, atol=1e-10)` (`kinetics/3_PoreDiffusion_ceq_Framework.py:118-132`). Axial transport uses a uniform-grid conservative face flux with positive-flow upwind convection and centered dispersion (`solvers/1_finite_difference_method.py:34-39`). Radial transport uses spherical shell fluxes and a zero-flux center (`:62-73`). The algebraic particle surface is eliminated using a linear film/diffusion relation (`:53-57`); the bulk inlet in model 4 is a Danckwerts-like flux (`kinetics/4...:10-11`, model 3 `3...:146-148`).

The named WENO module is not used by the supplied experiment. Its `SpatialOperators` subclass changes the axial derivative implementation, but the live solver’s `column_transport` contract is inherited from finite differences and model dispatch accepts it only based on presence of `SpatialOperators`.

## Severity-ranked findings

**Critical — units are not an auditable contract.** The experiment supplies values such as `dp=9e-5`, `dc=.0115`, `L=.6`, `Q=1e-7`, and diffusivities around `1e-7`, consistent with SI, and `CalculateAllVariables` computes SI geometry (`:270-314`). But the current documentation says `Rp`/spatial operators use cm and includes factors of 60 and `10^-4` that are absent from the live code. Conservation and comparison to CADET cannot be trusted until units are made explicit and tested dimensionally.

**High — scientific verification is missing.** There is no test suite or conservation diagnostic in the actual repository. No manufactured solution, grid convergence study, positivity test, or inlet/outlet mass-balance test is present. BDF tolerances alone do not establish physical accuracy.

**High — boundary and state semantics are complex.** Surface liquid is algebraic; surface loading may be diagnostic or absent depending on `binding_equilibrium` (`3...:49-53`, `66-72`). Pulse integration is split at `tinj` (`:124-136`). These choices can be correct, but require tests at the switch, zero feed, and surface flux continuity.

**Medium — local Jacobian work is wasteful.** Equilibrium mode forms a dense `Nc x Nc` matrix at every axial/radial evaluation and calls `np.linalg.solve` (`:87-91`). For one species this is scalar work; for many species it is a repeated small dense factorization. A closed-form or batched specialized solve should be benchmarked only after validating the derivation.

**Medium — numerical dispersion/stability is not quantified.** Upwind convection is first order and diffusive. The code does not calculate or report a CFL/Peclet condition. BDF is not subject to an explicit CFL limit in the same way as explicit methods, but spatial resolution, dispersion, stiffness, and tolerance coupling still control accuracy.

**Medium — sparsity is supplied but no analytical Jacobian is supplied.** `sparsity()` creates a LIL matrix through Python loops and converts it to CSC (`:100-116`). This helps finite-difference Jacobian estimation, but the pattern includes broad species-local blocks and WENO reach assumptions; there is no verification against actual dependencies.

**Low — allocation pressure.** `fields` concatenates arrays, `pack` concatenates derivatives, `radial_diffusion` allocates a flux tensor, and `np.diff`/`np.concatenate` create temporaries on every RHS call. This is a concrete optimization target, but algorithmic and units issues take priority.

## Recommended verification sequence

Add tests for pure radial diffusion, pure advection/dispersion, constant equilibrium, Langmuir Jacobian finite differences, pulse switch timing, positivity under representative tolerances, and total mass balance. Then run `Nz`/`Nr` refinement studies and compare outlet curves and integrated mass. Only after these pass should alternative discretizations or native kernels be judged.
