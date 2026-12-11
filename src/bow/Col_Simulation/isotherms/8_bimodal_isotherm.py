"""Bimodal ion-exchange isotherm (original catalogue case 9)."""
from dataclasses import dataclass

import numpy as np

from bow.Col_Simulation.misc.isotherm import _affinities, _species_parameter, _state


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    z_i: object
    sigma: object
    qo: float
    A: object
    B: object
    C: object
    ep_p: float

    def __post_init__(self):
        k = _affinities(self.K)
        object.__setattr__(self, "K", k)
        object.__setattr__(self, "qm", _species_parameter(self.qm, k.size, "qm"))
        for name in ("z_i", "A", "B", "C"):
            object.__setattr__(self, name, _species_parameter(getattr(self, name), k.size, name))
        object.__setattr__(self, "sigma", _species_parameter(self.sigma, k.size, "sigma", allow_zero=True))

    @property
    def nc(self):
        return self.K.size

    def c_eq(self, q, salt):
        q = _state(q, self.nc, "q")
        salt = np.broadcast_to(salt, q.shape)
        alpha = self.K * ((self.qo - (self.z_i + self.sigma)*q) / salt) ** self.z_i + self.ep_p
        beta = self.A / (1.0 + np.exp(self.B * (salt - self.C)))
        a = alpha*beta
        b = alpha + beta - q*beta
        return (-b + np.sqrt(b*b + 4.0*a*q)) / (2.0*a)
