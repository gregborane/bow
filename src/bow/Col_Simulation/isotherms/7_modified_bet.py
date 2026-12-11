"""Modified BET isotherm (original catalogue case 8)."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

from bow.Col_Simulation.misc.isotherm import _affinities, _species_parameter, _state
from bow.Col_Simulation.isotherms._kernels import modified_bet_forward


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    A1: float
    B1: float
    C1: float
    A2: float
    B2: float
    A3: float
    B3: float
    C3: float
    ep_p: float

    def __post_init__(self):
        k = _affinities(self.K)
        object.__setattr__(self, "K", k)
        for name in ("qm", "A1", "B1", "C1", "A2", "B2", "A3", "B3", "C3"):
            object.__setattr__(self, name, _species_parameter(getattr(self, name), k.size, name))

    @property
    def nc(self):
        return self.K.size

    def _parameters(self, salt):
        qm = self.A1 / (1.0 + np.exp(self.B1 * (salt - self.C1)))
        k = self.A2 * np.exp(-self.B2 * salt)
        k2 = self.A3 / (1.0 + np.exp(self.B3 * (salt - self.C3))) + 0.5
        return qm, k, k2

    def q_eq(self, c, salt):
        c = _state(c, self.nc, "c")
        salt = np.ascontiguousarray(np.broadcast_to(salt, c.shape))
        return modified_bet_forward(c, salt, self.A1,
            self.B1, self.C1, self.A2, self.B2, self.A3, self.B3, self.C3,
            self.ep_p)

    pore_q_eq = q_eq

    def c_eq(self, q, salt, c_context=None):
        q = _state(q, self.nc, "q")
        guess = q if c_context is None else np.asarray(c_context)
        shape = q.shape
        out = np.empty_like(q.reshape(-1, self.nc))
        salts = np.broadcast_to(salt, shape)[..., 0].reshape(-1)
        for i, (qi, ci, si) in enumerate(zip(q.reshape(-1, self.nc), guess.reshape(-1, self.nc), salts)):
            out[i] = least_squares(lambda x: self.q_eq(x, si) - qi, ci, bounds=(0.0, np.inf)).x
        return out.reshape(shape)
