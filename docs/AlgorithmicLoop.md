# BOW column-simulation workflow

`bow.Col_Simulation.main.run(inputs)` selects one numbered kinetics module,
isotherm module, and spatial backend; integrates the column; exports the outlet
curve; and returns the table and ordered species names.

## Configuration lifecycle

1. Create a `StoreInput`, set shared column/solution/operating fields, and add
   named `SpeciesParameters`.
2. Run `ErrorDetection().ValidateAll(inputs)`. Validation checks model IDs,
   required model-specific parameters, grid constraints, and the supported
   kinetic/isotherm combinations.
3. Run `inputs.CalculateAllVariables()`. This calculates geometry, SI grids,
   timing, phase ratios, and per-species mass-transfer results.
4. Call `run`. Numeric prefixes select modules. `build_isotherm` assembles
   parameters in species registration order; the solver must expose
   `SpatialOperators`.
5. The selected kinetics model integrates with SciPy BDF and returns fields.
   The output layer validates and writes the outlet table.

The runner currently permits kinetic IDs 3 and 4. Solver IDs 1 and 5 provide
spatial operators; IDs 2–4 are placeholders. Isotherm compatibility is listed
in [the input guide](InputsMethod.md).

## State and axes

Arrays use species on the final axis. The axial grid contains `Nz` cell
centres from `dz/2` to `L-dz/2`. The radial grid contains `Nr` nodes from the
particle surface `Rp` down to the centre. All lengths are metres.

For the shared pore framework:

| Field | Integrated shape | Reported shape |
|---|---|---|
| Interior pore concentration `c` | `(Nz, Nr-1, Nc)` | `(Nt, Nz, Nr, Nc)`, after reconstructing the surface |
| Loading `q` | `(Nz, Nr, Nc)`, or an empty radial axis in algebraic equilibrium mode | `(Nt, Nz, Nr, Nc)` |
| Bulk concentration `cm` | `(Nz, Nc)` | `(Nt, Nz, Nc)` |

The blocks are flattened in C order and packed as `c`, `q`, `cm`. The outlet
curve is `cm[:, -1, :]`.

## One right-hand-side evaluation

1. Unpack the trial state.
2. Reconstruct surface pore concentration from film transfer and pore
   conductivity.
3. If `binding_equilibrium` is false, evaluate the selected adsorption driving
   force. Kinetic 3 uses `kb * (c - c_eq)`; kinetic 4 uses
   `kb * (q_eq - q)`.
4. If `binding_equilibrium` is true, calculate loading from `q_eq` and solve
   the local storage system built from `loading_jacobian`. This path currently
   applies to isotherms 1 and 2.
5. Apply spherical particle diffusion, axial convection/dispersion, and film
   exchange, then repack the derivatives.

Negative BDF trial values are projected only where the constitutive call needs
the physical nonnegative domain; the signed kinetic driving force is retained
where implemented.

## Spatial backends

Solver 1 provides upwind axial convection, centred axial dispersion,
conservative spherical-shell diffusion, algebraic surface reconstruction, and
particle-interior reduction.

Solver 5 subclasses solver 1. It replaces the axial first derivative with a
WENO5 reconstruction in the interior, reduces to WENO3/upwind near boundaries,
and retains solver 1 for axial second derivatives and radial operations. It
sets a wider axial dependency radius for the BDF sparsity pattern and requires
at least seven axial cells.

WENO face reconstruction and the conservative spherical particle-diffusion
operator use cached Numba kernels. Their first call in a new environment pays
compilation/cache-loading overhead; repeated RHS evaluations use the compiled
paths. BDF orchestration, interpolation, and sparse Jacobian construction stay
in SciPy/Python.

Solver files 2, 3, and 4 intentionally contain only reservation docstrings.
They cannot run until they implement the complete `SpatialOperators` contract.

## Time integration

The initial column state is zero. BDF uses `rtol=1e-6`, `atol=1e-10`, and a
sparse dependency pattern derived from radial neighbors, local component
coupling, and the selected axial stencil radius.

A step feed remains active through the simulation. A pulse splits integration
at `tinj = Vinj/Q`; the final state of the feed interval initializes the
zero-feed interval. Requested `Nt` times are output samples, not fixed solver
steps.

## Results

The result object contains `t`, `c`, `q`, `cm`, and `breakthrough`. The output
layer converts `t` and `breakthrough` into a table whose header is `time`
followed by `outlet_concentration_<species>` in registration order. Output
directories should be isolated when running tests or comparisons.
