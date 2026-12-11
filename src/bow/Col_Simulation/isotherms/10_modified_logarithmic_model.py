"""Modified logarithmic isotherm (original catalogue case 11)."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

from bow.Col_Simulation.misc.isotherm import _affinities, _species_parameter, _state


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    A1: float
    B1: float
    A2: float
    B2: float
    C2: float
    ep_p: float

    def __post_init__(self):
        k = _affinities(self.K)
        object.__setattr__(self, "K", k)
        for name in ("qm", "A1", "B1", "A2", "B2", "C2"):
            object.__setattr__(self, name, _species_parameter(getattr(self, name), k.size, name))

    @property
    def nc(self):
        return self.K.size

    def q_eq(self, c, salt):
        c = _state(c, self.nc, "c")
        salt = np.broadcast_to(salt, c.shape)
        beta = 1.0 / (1.0 + np.exp(-self.A1*(salt-self.B1)))
        qm = self.A2 / (1.0 + np.exp(self.B2*(salt-self.C2)))
        power = c**beta
        return qm*power/(1.0+power) + self.ep_p*c

    def c_eq(self, q, salt, c_context=None):
        q = _state(q, self.nc, "q")
        guess = q if c_context is None else np.asarray(c_context)
        shape = q.shape
        out = np.empty_like(q.reshape(-1, self.nc))
        salts = np.broadcast_to(salt, shape)[..., 0].reshape(-1)
        for i, (qi, ci, si) in enumerate(zip(q.reshape(-1, self.nc), guess.reshape(-1, self.nc), salts)):
            out[i] = least_squares(lambda x: self.q_eq(x, si) - qi, ci, bounds=(0.0, np.inf)).x
        return out.reshape(shape)
