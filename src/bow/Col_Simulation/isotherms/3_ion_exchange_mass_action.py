"""Ion-exchange mass-action isotherm (original catalogue case 3)."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

from bow.Col_Simulation.misc.isotherm import _affinities, _species_parameter, _state


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    z_i: object
    qo: float
    kinf: object = 0.0
    theta: float = 1.0

    def __post_init__(self):
        k = _affinities(self.K)
        object.__setattr__(self, "K", k)
        object.__setattr__(self, "qm", _species_parameter(self.qm, k.size, "qm"))
        object.__setattr__(self, "z_i", _species_parameter(self.z_i, k.size, "z_i"))
        object.__setattr__(self, "kinf", _species_parameter(self.kinf, k.size, "kinf", allow_zero=True))

    @property
    def nc(self):
        return self.K.size

    def c_eq(self, q, salt):
        q = _state(q, self.nc, "q")
        salt = np.broadcast_to(salt, q.shape)
        free = self.qo - np.sum(self.z_i * q, axis=-1, keepdims=True)
        return q / (self.K * (free / salt) ** self.z_i + self.kinf / self.theta)

    def pore_c_eq(self, c, q, salt, **_):
        return self.c_eq(q, salt)

    def q_eq(self, c, salt):
        c = _state(c, self.nc, "c")
        shape = c.shape
        flat = c.reshape(-1, self.nc)
        salts = np.broadcast_to(salt, shape)[..., 0].reshape(-1)
        out = np.empty_like(flat)
        for i, (ci, si) in enumerate(zip(flat, salts)):
            def residual(q):
                free = self.qo - np.dot(self.z_i, q)
                return q - (self.K * (free / si) ** self.z_i + self.kinf / self.theta) * ci
            out[i] = least_squares(
                residual, ci, bounds=(0.0, self.qo / np.max(self.z_i)),
                ftol=1e-12, xtol=1e-12, gtol=1e-12,
            ).x
        return out.reshape(shape)
