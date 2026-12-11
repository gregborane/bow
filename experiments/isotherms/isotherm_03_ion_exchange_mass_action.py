"""Isotherm 3 input example; constitutive law only in the current pore runner."""
from bow.Col_Simulation.inputs.CalculateAllVariables import SpeciesParameters
try:
    from experiments.isotherms.common import base_inputs, prepare
except ModuleNotFoundError:
    from common import base_inputs, prepare


def build_inputs():
    p = base_inputs(3, 1)
    p.qo = 200.0
    p.AddSpecies("Protein_A", SpeciesParameters(
        kc=1, K=5, qm=1, z_i=4, Cfeed=1,
    ))
    return prepare(p)


if __name__ == "__main__":
    build_inputs()
    print("Isotherm 3 inputs validated; no compatible current pore kinetic model.")
