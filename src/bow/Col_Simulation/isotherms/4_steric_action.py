"""Steric mass-action isotherm (original catalogue case 4)."""
from dataclasses import dataclass

import numpy as np

from bow.Col_Simulation.misc.isotherm import _affinities, _species_parameter, _state
from bow.Col_Simulation.isotherms._kernels import steric_pore_inverse


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    z_i: object
    sigma: object
    qo: float
    kinf: object = 0.0
    theta: float = 1.0

    def __post_init__(self):
        k = _affinities(self.K)
        object.__setattr__(self, "K", k)
        object.__setattr__(self, "qm", _species_parameter(self.qm, k.size, "qm"))
        object.__setattr__(self, "z_i", _species_parameter(self.z_i, k.size, "z_i"))
        object.__setattr__(self, "sigma", _species_parameter(self.sigma, k.size, "sigma", allow_zero=True))
        object.__setattr__(self, "kinf", _species_parameter(self.kinf, k.size, "kinf", allow_zero=True))

    @property
    def nc(self):
        return self.K.size

    def c_eq(self, q, salt, c_context=None):
        q = _state(q, self.nc, "q")
        salt = np.broadcast_to(salt, q.shape)
        ep = self.kinf / self.theta
        bound = q if c_context is None else q - ep * _state(c_context, self.nc, "c_context")
        free = self.qo - np.sum((self.z_i + self.sigma) * bound, axis=-1, keepdims=True)
        return q / (self.K * (free / salt) ** self.z_i + ep)

    def pore_c_eq(self, c, q, salt, **_):
        q = _state(q, self.nc, "q")
        salt = np.ascontiguousarray(np.broadcast_to(salt, q.shape))
        return steric_pore_inverse(q, salt, self.K,
                                   self.z_i, self.sigma, self.qo)
