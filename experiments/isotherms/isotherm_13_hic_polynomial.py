"""Isotherm 13 input example; constitutive law only in the current pore runner."""
from bow.Col_Simulation.inputs.CalculateAllVariables import SpeciesParameters
try:
    from experiments.isotherms.common import base_inputs, prepare
except ModuleNotFoundError:
    from common import base_inputs, prepare


def build_inputs():
    p = base_inputs(13, 1)
    p.AddSpecies("Protein_A", SpeciesParameters(
        kc=1, Cfeed=.1, K=1, qm=1, ko=50, A=2, B=4, C=.5,
        pa=1, pb=.1, pc=.01, pd=.1,
    ))
    return prepare(p)


if __name__ == "__main__":
    build_inputs()
    print("Isotherm 13 inputs validated; no compatible current pore kinetic model.")
