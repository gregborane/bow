"""Linearized steric mass-action isotherm (original catalogue case 5)."""
from dataclasses import dataclass

import numpy as np

from bow.Col_Simulation.misc.isotherm import _affinities, _species_parameter, _state


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    z_i: object
    A: object
    kinf: object = 0.0
    theta: float = 1.0

    def __post_init__(self):
        k = _affinities(self.K, allow_zero=True)
        object.__setattr__(self, "K", k)
        object.__setattr__(self, "qm", _species_parameter(self.qm, k.size, "qm"))
        object.__setattr__(self, "z_i", _species_parameter(self.z_i, k.size, "z_i"))
        object.__setattr__(self, "A", _species_parameter(self.A, k.size, "A"))
        object.__setattr__(self, "kinf", _species_parameter(self.kinf, k.size, "kinf", allow_zero=True))

    @property
    def nc(self):
        return self.K.size

    def _slope(self, salt, shape):
        salt = np.broadcast_to(salt, shape)
        return (self.A * salt ** -self.z_i + self.kinf) / self.theta

    def q_eq(self, c, salt):
        c = _state(c, self.nc, "c")
        return c * self._slope(salt, c.shape)

    pore_q_eq = q_eq

    def c_eq(self, q, salt):
        q = _state(q, self.nc, "q")
        return q / np.minimum(self._slope(salt, q.shape), 1000.0)

    def pore_c_eq(self, c, q, salt, **_):
        return self.c_eq(q, salt)

    def loading_jacobian(self, c, salt):
        c = _state(c, self.nc, "c")
        return self._slope(salt, c.shape)[..., :, None] * np.eye(self.nc)
