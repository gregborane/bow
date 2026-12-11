"""Isotherm 6: runnable callback-based interpolation example."""
import numpy as np

from bow.Col_Simulation.inputs.CalculateAllVariables import SpeciesParameters
try:
    from experiments.isotherms.common import base_inputs, prepare, run_example
except ModuleNotFoundError:
    from common import base_inputs, prepare, run_example

MODEL_ID = 6


def forward(salt, concentration, pH=None):
    return np.asarray(concentration) * (1.0 + 100.0 / np.asarray(salt))


def inverse(salt, loading, pH=None):
    return np.asarray(loading) / (1.0 + 100.0 / np.asarray(salt))


def build_inputs():
    p = base_inputs(MODEL_ID, 4)
    p.isotherm_forward, p.isotherm_inverse = forward, inverse
    p.AddSpecies("Protein_A", SpeciesParameters(
        Do=1e-9, De=1e-10, Dl=2e-7, kb=10, Cfeed=1, K=1, qm=1,
    ))
    return prepare(p)


def run_simulation(output_dir=None):
    return run_example(build_inputs(), MODEL_ID, globals().get("__file__"), output_dir)


if __name__ == "__main__":
    run_simulation()
