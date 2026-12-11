"""Shared column template used by the numbered isotherm examples."""

from pathlib import Path

from bow.Col_Simulation.inputs.CalculateAllVariables import (
    ColumnParameters,
    SolutionParameters,
    StoreInput,
)
from bow.Col_Simulation.inputs.VarError import ErrorDetection
from bow.Col_Simulation.main import run


def base_inputs(isotherm_model: int, kinetic_model: int) -> StoreInput:
    inputs = StoreInput()
    inputs.SetColumn(
        ColumnParameters(
            dp=9.0e-5,
            dc=0.0115,
            L=0.06,
            e=0.37,
            ep_p=0.33,
            ep_s=0.70,
        )
    )
    inputs.SetSolution(
        SolutionParameters(
            Cso=100.0,
            Csf=100.0,
            pHo=7.0,
            pHf=7.0,
            nu=1.0e-6,
        )
    )
    inputs.Q = 1.0e-7
    inputs.CVfinal = 2.0
    inputs.Nt, inputs.Nz, inputs.Nr = 51, 20, 5
    inputs.Vinj = 1.0e-6
    inputs.CVwash = 1.0
    inputs.CVG = 1.0
    inputs.InputType = 1
    inputs.ElutionType = 1
    inputs.KineticModel = kinetic_model
    inputs.IsothermModel = isotherm_model
    inputs.SolverModel = 1
    inputs.binding_equilibrium = False
    return inputs


def prepare(inputs: StoreInput) -> StoreInput:
    ErrorDetection().ValidateAll(inputs)
    inputs.CalculateAllVariables()
    return inputs


def run_example(inputs: StoreInput, model_id: int, source=None, output_dir=None):
    config_file = Path(source) if source is not None else None
    return run(
        inputs,
        experiment_id=f"isotherm_{model_id:02d}",
        output_dir=output_dir,
        config_file=config_file,
    )
