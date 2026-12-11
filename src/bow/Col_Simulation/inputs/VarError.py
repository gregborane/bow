"""Validation of shared chromatography inputs and N species parameters."""

from dataclasses import fields
from numbers import Real

from bow.Col_Simulation.inputs.CalculateAllVariables import (
    SpeciesParameters,
    StoreInput,
)


class ErrorDetection:
    """Validate numeric inputs, selected models, and every registered species."""

    def CheckIsNumber(self, input: StoreInput):
        """Check all supplied shared and species-specific input values."""
        invalid = {}

        for name in input.INPUT_NAMES:
            value = getattr(input, name)
            if value is not None and (
                isinstance(value, bool) or not isinstance(value, Real)
            ):
                invalid[name] = value

        for species_name, parameters in input.species.items():
            if not isinstance(parameters, SpeciesParameters):
                invalid[f"species[{species_name!r}]"] = parameters
                continue
            for field in fields(parameters):
                parameter_name = field.name
                value = getattr(parameters, parameter_name)
                if value is not None and (
                    isinstance(value, bool) or not isinstance(value, Real)
                ):
                    invalid[f"species[{species_name!r}].{parameter_name}"] = value

        if invalid:
            raise ValueError(f"Input parameters must be numeric: {invalid}")

    def ValidateInput(self, input: int):
        """1 = step input; 2 = pulse input."""
        if input not in (1, 2):
            raise ValueError(f"InputType must be 1 or 2; got {input}")

    def ValidateElution(self, elution: int):
        """1 = isocratic; 2-6 = gradient variants."""
        if elution not in range(1, 7):
            raise ValueError(f"ElutionType must be between 1 and 6; got {elution}")

    def ValidateRate(self, kinetic: int):
        """1-6 = documented rate-model selections."""
        if kinetic not in range(1, 7):
            raise ValueError(f"KineticModel must be between 1 and 6; got {kinetic}")
    
    def ValidateSolver(self, solver: int, Nz: int):
        if solver not in range(1, 6):
            raise ValueError("SolverModel must be between 1 and 5")
        if solver == 5 and Nz < 7:
            raise ValueError("WENO5 requires at least seven axial cells")

    def ValidateIsotherm(self, isotherm: int, kinetic: int):
        """Keep the original allowed isotherms for each solver."""
        allowed_by_solver = {
            1: set(range(1, 15)),
            2: {1, 2, 3, 4, 5, 6, 9},
            3: {1, 2, 4, 5, 6, 9, 12},
            4: {1, 2, 5, 6, 7, 9},
        }
        allowed = allowed_by_solver.get(kinetic)
        if allowed is not None and isotherm not in allowed:
            raise ValueError(
                f"IsothermModel {isotherm} is not supported by KineticModel "
                f"{kinetic}; allowed values: {sorted(allowed)}"
            )

    def CheckRequiredInputs(self, input: StoreInput):
        """Require shared and species-specific inputs for the selected models."""
        if not input.species:
            raise ValueError("At least one species must be added to the simulation")

        required = [
            *input.COLUMN_INPUTS,
            "Q", "CVfinal", "Nt", "Nz", "Nr", "InputType",
            "ElutionType", "KineticModel", "SolverModel", "IsothermModel",
        ]
        if input.InputType == 2:
            required.extend(("Vinj", "CVwash"))
        if input.ElutionType != 1:
            required.extend(("CVG", "Cso", "Csf", "pHo", "pHf"))
        if input.KineticModel in (3, 4, 5):
            required.append("nu")

        missing = [name for name in required if getattr(input, name) is None]
        if missing:
            raise ValueError(f"Missing required shared inputs: {', '.join(missing)}")

        required_by_isotherm = {
            1: ("K", "qm"), 2: ("K", "qm"),
            3: ("K", "qm", "z_i"),
            4: ("K", "qm", "z_i", "sigma"),
            5: ("K", "qm", "z_i", "A"),
            7: ("K", "qm", "A1", "B1", "C1", "A2", "B2", "A3", "B3", "C3"),
            8: ("K", "qm", "z_i", "sigma", "A", "B", "C"),
            9: ("K", "qm", "Beta", "A1", "B1", "C1", "A2", "B2", "A3", "B3", "C3"),
            10: ("K", "qm", "A1", "B1", "A2", "B2", "C2"),
            11: ("K", "qm"),
            12: ("K", "qm", "ko", "A", "B", "C"),
            13: ("K", "qm", "ko", "A", "B", "C", "pa", "pb", "pc", "pd"),
        }
        if input.IsothermModel in (3, 4, 8) and input.qo is None:
            raise ValueError(f"IsothermModel {input.IsothermModel} requires shared input qo")
        if input.IsothermModel == 6 and (
                not callable(input.isotherm_forward) or not callable(input.isotherm_inverse)):
            raise ValueError("IsothermModel 6 requires callable isotherm_forward and isotherm_inverse")

        for species_name, parameters in input.species.items():
            if not isinstance(parameters, SpeciesParameters):
                raise TypeError(
                    f"Species {species_name!r} must use SpeciesParameters"
                )
            species_required = list(required_by_isotherm.get(input.IsothermModel, ()))
            if input.KineticModel == 1:
                species_required.append("kc")
            elif input.KineticModel in (3, 4, 5):
                species_required.append("Do")

            species_missing = [
                name for name in species_required
                if getattr(parameters, name) is None
            ]
            if species_missing:
                raise ValueError(
                    f"Species {species_name!r} is missing required inputs: "
                    f"{', '.join(species_missing)}"
                )

    def CheckRanges(self, input: StoreInput):
        """Check physical and numerical ranges for shared and species inputs."""
        for name in ("dp", "dc", "L", "Q"):
            if getattr(input, name) <= 0:
                raise ValueError(f"{name} must be positive")
        if not 0 < input.e < 1:
            raise ValueError("e must be between 0 and 1 (exclusive)")
        for name in ("ep_s", "ep_p", "CVfinal"):
            if getattr(input, name) < 0:
                raise ValueError(f"{name} cannot be negative")
        for name in ("Nt", "Nz", "Nr"):
            value = getattr(input, name)
            if isinstance(value, bool) or not isinstance(value, int) or value < 2:
                raise ValueError(f"{name} must be an integer >= 2")

        if input.InputType == 2 and (input.Vinj < 0 or input.CVwash < 0):
            raise ValueError("Vinj and CVwash cannot be negative")
        if input.ElutionType != 1 and input.CVG <= 0:
            raise ValueError("CVG must be positive for gradient elution")
        if input.KineticModel in (3, 4, 5) and input.nu <= 0:
            raise ValueError("nu must be positive")

        for species_name, parameters in input.species.items():
            if input.KineticModel == 2 and parameters.kc < 0:
                raise ValueError(f"kc for species {species_name!r} cannot be negative")
            if input.KineticModel in (3, 4, 5) and parameters.Do <= 0:
                raise ValueError(f"Do for species {species_name!r} must be positive")

    def ValidateAll(self, input: StoreInput):
        """Run all validation checks and return the validated StoreInput."""
        self.CheckIsNumber(input)
        self.CheckRequiredInputs(input)
        self.ValidateInput(input.InputType)
        self.ValidateElution(input.ElutionType)
        self.ValidateRate(input.KineticModel)
        self.ValidateSolver(input.SolverModel, input.Nz)
        self.ValidateIsotherm(input.IsothermModel, input.KineticModel)
        self.CheckRanges(input)
        return input
