"""Polynomial HIC inverse isotherm (original catalogue case 14)."""

from dataclasses import dataclass

import numpy as np

from bow.Col_Simulation.misc.isotherm import _affinities, _species_parameter, _state


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    ko: float
    A: float
    B: float
    C: float
    pa: float
    pb: float
    pc: float
    pd: float
    theta: float = 1.0
    km: float = 0.0

    def __post_init__(self):
        k = _affinities(self.K, allow_zero=True)
        object.__setattr__(self, "K", k)
        for name in ("qm", "ko", "A", "B", "C", "pa", "pb", "pc", "pd"):
            values = np.asarray(getattr(self, name), dtype=float)
            if values.ndim == 0:
                values = np.full(k.size, float(values))
            object.__setattr__(self, name, values)

    @property
    def nc(self):
        return self.K.size

    def c_eq(self, q, salt):
        q = _state(q, self.nc, "q")
        salt = np.abs(np.broadcast_to(salt, q.shape)) / 1000.0
        k = (
            (
                self.km
                + self.ko
                * np.exp(
                    -self.B * np.sqrt(salt) / (1.0 + self.C * np.sqrt(salt))
                    + self.A * salt
                )
            )
            / self.theta
            / self.pa
        )
        a = q * k * self.pc - k * self.pd
        b = q * k * self.pb - k * self.pa
        return (-b - np.sqrt(b * b - 4.0 * a * q)) / (2.0 * a)
