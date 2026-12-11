# Audit benchmark record

This file records the only executed performance experiment in this audit. It is intentionally separate from production code.

## Workload

The run used the same physical parameters as `experiments/VarInputs.py` for one species, with `CVfinal=10`, `Nt=21`, `Nz=10`, `Nr=5` to keep the audit run short. It selected `KineticModel=4`, `IsothermModel=2`, `SolverModel=1`, pulse input, and `binding_equilibrium=True`. Inputs were validated and derived variables calculated before timing. Results were written to temporary directories under `/tmp`.

## Command shape

```text
python - <<'PY'
import sys, cProfile, pstats, time
sys.path.insert(0, "src")
# construct StoreInput with the workload above
# ErrorDetection().ValidateAll(p); p.CalculateAllVariables()
# run(p, experiment_id="profile", output_dir="/tmp/bow-audit-profile")
PY
```

The actual invocation was run twice in one process: once to warm imports and once under `cProfile`. No benchmark implementation was added to the repository.

## Results

| Measurement | Result |
|---|---:|
| Cold total | 0.5129 s |
| Warm total | 0.1448 s |
| Warm RHS calls | 856 |
| Warm BDF steps shown | 414 |
| Warm cProfile calls | 176,975 |
| Warm `rhs` cumulative | 0.091 s |
| `fields` cumulative | 0.027 s |
| `particle_interior` cumulative | 0.018 s |
| `radial_diffusion` cumulative | 0.014 s |
| Langmuir `loading_jacobian` cumulative | 0.013 s |
| `np.linalg.solve` cumulative | 0.012 s |
| `column_transport` cumulative | 0.011 s |

The nested profile times overlap. They are not additive. Hardware, exact package build, and process CPU policy were not recorded, so these numbers are a local baseline rather than a portable performance claim.

## Accuracy status

The run completed successfully and returned a `(21, 2)` outlet table. No mass-conservation assertion was made because the repository does not define a complete unit-consistent mass diagnostic. Therefore this is a performance smoke test, not a validated scientific benchmark.
