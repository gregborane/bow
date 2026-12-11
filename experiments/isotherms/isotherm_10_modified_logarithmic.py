"""Isotherm 10 input example; constitutive law only in the current pore runner."""
from bow.Col_Simulation.inputs.CalculateAllVariables import SpeciesParameters
try:
    from experiments.isotherms.common import base_inputs, prepare
except ModuleNotFoundError:
    from common import base_inputs, prepare


def build_inputs():
    p = base_inputs(10, 1)
    p.AddSpecies("Protein_A", SpeciesParameters(
        kc=1, Cfeed=.1, K=1, qm=1,
        A1=.02, B1=100, A2=10, B2=.02, C2=100,
    ))
    return prepare(p)


if __name__ == "__main__":
    build_inputs()
    print("Isotherm 10 inputs validated; no compatible current pore kinetic model.")
