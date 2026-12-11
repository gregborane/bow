"""Salt-modified Langmuir isotherm (original catalogue case 10)."""
from dataclasses import dataclass

import numpy as np

from bow.Col_Simulation.misc.isotherm import _affinities, _species_parameter, _state
from bow.Col_Simulation.isotherms._kernels import bilinear_langmuir_forward


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    Beta: object
    A1: float
    B1: float
    C1: float
    A2: float
    B2: float
    A3: float
    B3: float
    C3: float

    def __post_init__(self):
        k = _affinities(self.K)
        object.__setattr__(self, "K", k)
        for name in ("qm", "Beta", "A1", "B1", "C1", "A2", "B2", "A3", "B3", "C3"):
            object.__setattr__(self, name, _species_parameter(getattr(self, name), k.size, name))

    @property
    def nc(self):
        return self.K.size

    def _parameters(self, salt, shape):
        salt = np.broadcast_to(salt, shape)
        qm = self.A1 / (1.0 + np.exp(self.B1*(salt-self.C1)))
        k = self.A2 * np.exp(-self.B2*salt)
        phase = np.exp(-(salt-self.C3)**2/self.B3) / self.A3
        return qm, k, phase

    def c_eq(self, q, salt):
        q = _state(q, self.nc, "q")
        qm, k, phase = self._parameters(salt, q.shape)
        a = k*phase
        b = k*(qm-q) + phase
        return (-b + np.sqrt(b*b + 4.0*a*q)) / (2.0*a)

    def pore_q_eq(self, c, **_):
        c = _state(c, self.nc, "c")
        return bilinear_langmuir_forward(c, self.K,
                                         self.qm, self.Beta)

    def pore_c_eq(self, c, q, **_):
        q = _state(q, self.nc, "q")
        k = np.asarray(self.K)
        beta = np.asarray(self.Beta)
        a = beta*k
        b = np.asarray(self.qm)*k + beta - q*k
        return (-b + np.sqrt(b*b + 4.0*a*q)) / (2.0*a)
