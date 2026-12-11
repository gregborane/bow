"""Isotherm 12: runnable hydrophobic-interaction input example."""
from bow.Col_Simulation.inputs.CalculateAllVariables import SpeciesParameters
try:
    from experiments.isotherms.common import base_inputs, prepare, run_example
except ModuleNotFoundError:
    from common import base_inputs, prepare, run_example

MODEL_ID = 12


def build_inputs():
    p = base_inputs(MODEL_ID, 3)
    p.AddSpecies("Protein_A", SpeciesParameters(
        Do=1e-9, De=1e-10, Dl=2e-7, kb=10, Cfeed=.1, K=1, qm=1,
        ko=50, A=2, B=4, C=.5,
    ))
    return prepare(p)


def run_simulation(output_dir=None):
    return run_example(build_inputs(), MODEL_ID, globals().get("__file__"), output_dir)


if __name__ == "__main__":
    run_simulation()
