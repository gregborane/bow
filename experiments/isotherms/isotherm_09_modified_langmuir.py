"""Isotherm 9: runnable modified/pore-bilinear Langmuir input example."""
from bow.Col_Simulation.inputs.CalculateAllVariables import SpeciesParameters
try:
    from experiments.isotherms.common import base_inputs, prepare, run_example
except ModuleNotFoundError:
    from common import base_inputs, prepare, run_example

MODEL_ID = 9


def build_inputs():
    p = base_inputs(MODEL_ID, 4)
    p.AddSpecies("Protein_A", SpeciesParameters(
        Do=1e-9, De=1e-10, Dl=2e-7, kb=10, Cfeed=.1, K=2, qm=10, Beta=.2,
        A1=10, B1=.02, C1=100, A2=2, B2=.01,
        A3=2, B3=1000, C3=100,
    ))
    return prepare(p)


def run_simulation(output_dir=None):
    return run_example(build_inputs(), MODEL_ID, globals().get("__file__"), output_dir)


if __name__ == "__main__":
    run_simulation()
