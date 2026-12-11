# Configuring a BOW column simulation

Create one `StoreInput`, add every solute as a named `SpeciesParameters`,
validate it, calculate derived variables, and pass it to
`bow.Col_Simulation.main.run`. Species registration order is preserved in all
parameter vectors, state arrays, outlet columns, and exported CSV headers.

```python
from bow.Col_Simulation.inputs.CalculateAllVariables import (
    ColumnParameters, SolutionParameters, SpeciesParameters, StoreInput,
)
from bow.Col_Simulation.inputs.VarError import ErrorDetection
from bow.Col_Simulation.main import run

p = StoreInput()
p.SetColumn(ColumnParameters(dp=50e-6, dc=5e-3, L=.1, e=.35,
                             ep_p=.62, ep_s=.62))
p.SetSolution(SolutionParameters(Cso=100, Csf=100, pHo=7, pHf=7,
                                 nu=1e-6))
p.AddSpecies("protein", SpeciesParameters(
    Do=3.7e-10, De=6e-11, Dl=0, kb=1000,
    Cfeed=1, K=99, qm=50,
))
p.Q = 1e-7
p.CVfinal = 5
p.Nt, p.Nz, p.Nr = 101, 40, 10
p.InputType, p.ElutionType = 1, 1
p.KineticModel, p.IsothermModel, p.SolverModel = 3, 2, 1

ErrorDetection().ValidateAll(p)
p.CalculateAllVariables()
table, names = run(p)
```

All geometry and transport values use SI units. Concentrations and loadings
may use another internally consistent basis (for example mol/m³ or mM), but
every isotherm parameter must use that same basis.

## Primary selections

| Setting | Supported runtime choices |
|---|---|
| `InputType` | 1 step; 2 pulse |
| `ElutionType` | 1 isocratic; 2–6 environment-profile variants |
| `KineticModel` | 3 concentration-driven pore model; 4 loading-driven pore model |
| `SolverModel` | 1 finite differences; 5 WENO5 convection with FDM diffusion |
| `IsothermModel` | Depends on kinetic direction; see below |

Pulse duration is `tinj = Vinj / Q`; final time is
`tfinal = CVfinal * Vc / Q`. Values are already SI, so no factor of 60 is
applied. For non-isocratic runs, kinetic model 3 expects `salt_profile` and
`pH_profile`; model 4 expects `salt_profile`. Each profile is a tuple of time
axis, axial-position axis, and a finite value table spanning the run.

## Isotherm compatibility

| ID | Model | Kinetic 3 (`c_eq`) | Kinetic 4 (`q_eq`) | Required additional inputs |
|---:|---|:---:|:---:|---|
| 1 | Linear | Yes | Yes | `K`, `qm` |
| 2 | Competitive Langmuir | Yes | Yes | `K`, `qm` |
| 3 | Ion-exchange mass action | No | No | `K`, `qm`, `z_i`, shared `qo` |
| 4 | Steric mass action | Yes | No | `K`, `qm`, `z_i`, `sigma`, shared `qo` |
| 5 | Linear steric mass action | Yes | Yes | `K`, `qm`, `z_i`, `A` |
| 6 | Interpolated | Yes | Yes | callable `isotherm_forward`, `isotherm_inverse` |
| 7 | Modified BET | No | Yes | `A1`, `B1`, `C1`, `A2`, `B2`, `A3`, `B3`, `C3` |
| 8 | Bimodal | No | No | `z_i`, `sigma`, `A`, `B`, `C`, shared `qo` |
| 9 | Modified Langmuir / pore bilinear | Yes | Yes | `Beta`, `A1`, `B1`, `C1`, `A2`, `B2`, `A3`, `B3`, `C3` |
| 10 | Modified logarithmic | No | No | `A1`, `B1`, `A2`, `B2`, `C2` |
| 11 | Linear steric mass action with pH | No | No | Uses its module defaults in the current factory |
| 12 | HIC | Yes | No | `ko`, `A`, `B`, `C` |
| 13 | Polynomial HIC | No | No | `ko`, `A`, `B`, `C`, `pa`, `pb`, `pc`, `pd` |

“No” means the constitutive equation exists, but the selected pore kinetic
model needs an equilibrium direction that the original model does not provide.
Validation rejects those combinations. Do not infer runtime support merely
from the presence of a numbered file.

`binding_equilibrium=True` replaces kinetic loading with an algebraic storage
Jacobian. It is currently supported by isotherms 1 and 2 only; the other
models do not all provide `loading_jacobian`.

## Adsorption parameters and units

Model-specific values belong to each `SpeciesParameters`, except shared `qo`
and interpolation callbacks on `StoreInput`. The source comments in
`CalculateAllVariables.py` list every applicable model ID.

| Parameter | Meaning and unit basis |
|---|---|
| `K` | Affinity, commonly inverse liquid concentration; follow the selected equation. |
| `qm` | Capacity/loading scale, in the same units as `q`. |
| `z_i`, `sigma` | Effective charge and steric factor; dimensionless. `z_i` is distinct from `inputs.z`, the axial grid in metres. |
| `qo` | Shared ligand density, in the concentration/loading basis of the ion-exchange equation. |
| `A`, `B`, `C` | Model-dependent fitted coefficients. Models 12–13 evaluate salt as mol/L (`salt/1000`). |
| `Beta` | Model 9 pore-law linear partition coefficient, `q/c`. |
| `A1`–`C3` | Fitted capacity, affinity, salt midpoint/slope, or Gaussian parameters; exact units are documented beside each dataclass field. |
| `ko` | Zero-salt HIC partition coefficient, `q/c`. |
| `pa`–`pd` | Model 13 polynomial coefficients; units must make its quadratic equation consistent. |

Transport fields retain SI units: `Do`, `De`, and `Dl` are m²/s; calculated or
supplied `kf` is m/s; `kb` is consistent with the selected adsorption driving
force; `Cfeed` uses the liquid-concentration basis.

## Spatial solvers

| ID | File | Status |
|---:|---|---|
| 1 | `1_finite_difference_method.py` | Implemented: axial upwind convection, central dispersion, conservative spherical particle diffusion. |
| 2 | `2_finite_volume_method.py` | Placeholder; no `SpatialOperators`. |
| 3 | `3_finite_element_method.py` | Placeholder; no `SpatialOperators`. |
| 4 | `4_orthogonal_collocation_on_finite_elements.py` | Placeholder; no `SpatialOperators`. |
| 5 | `5_weighted_essentially_non_oscillatory.py` | Implemented: WENO5 axial convection, reduced boundary stencils, inherited FDM dispersion and particle operators. Requires `Nz >= 7`. |

Selection imports the numbered module, but `run` requires it to expose
`SpatialOperators`. Consequently IDs 2–4 fail clearly and are not alternative
working discretizations.

## Lifecycle and output

Call validation before calculating derived values, and recalculate whenever
flow, geometry, grid, timing, solution properties, or species change. `run`
returns a numeric table with time in its first column and one outlet column per
species, plus the ordered species names. It also publishes `run.csv` under the
selected output directory. See [the numerical workflow](AlgorithmicLoop.md)
for state layout and integration details.

## Running examples in a terminal or notebook

Each supported example exposes `build_inputs()` and `run_simulation()`. From
the repository root, a terminal can use either form:

```sh
python -m experiments.isotherms.isotherm_04_steric_mass_action
python experiments/isotherms/isotherm_04_steric_mass_action.py
```

In a Jupyter notebook, import the example and choose an output directory:

```python
from experiments.isotherms.isotherm_04_steric_mass_action import run_simulation

table, species = run_simulation(output_dir="notebook_run_04")
```

`run_simulation()` does not depend on `__file__` in a notebook. Models marked
unsupported in the compatibility table expose `build_inputs()` for inspecting
and validating their constitutive inputs, but do not expose a simulation entry
point until a compatible kinetic direction exists.
