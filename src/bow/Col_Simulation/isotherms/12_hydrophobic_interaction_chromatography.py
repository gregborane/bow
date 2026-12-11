"""Hydrophobic-interaction chromatography isotherm (original case 13)."""
from dataclasses import dataclass

import numpy as np

from bow.Col_Simulation.misc.isotherm import _affinities, _species_parameter, _state
from bow.Col_Simulation.isotherms._kernels import hic_pore_inverse


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    ko: float
    A: float
    B: float
    C: float
    theta: float = 1.0
    km: float = 0.0

    def __post_init__(self):
        k = _affinities(self.K, allow_zero=True)
        object.__setattr__(self, "K", k)
        for name in ("qm", "ko", "A", "B", "C"):
            object.__setattr__(self, name, _species_parameter(getattr(self, name), k.size, name))

    @property
    def nc(self):
        return self.K.size

    def _slope(self, salt, shape, include_mobile=True):
        salt = np.abs(np.broadcast_to(salt, shape)) / 1000.0
        value = self.ko * np.exp(-self.B*np.sqrt(salt)/(1.0+self.C*np.sqrt(salt)) + self.A*salt)
        return ((self.km + value) if include_mobile else value) / self.theta

    def q_eq(self, c, salt):
        c = _state(c, self.nc, "c")
        return c * self._slope(salt, c.shape)

    def c_eq(self, q, salt):
        q = _state(q, self.nc, "q")
        return q / np.minimum(self._slope(salt, q.shape), 100000.0)

    def pore_c_eq(self, c, q, salt, **_):
        q = _state(q, self.nc, "q")
        salt = np.ascontiguousarray(np.broadcast_to(salt, q.shape))
        return hic_pore_inverse(q, salt, self.ko,
                                self.A, self.B, self.C, self.theta)
