"""pH-dependent linear steric mass-action model (original case 12)."""
from dataclasses import dataclass

import numpy as np

from bow.Col_Simulation.misc.isotherm import _affinities, _species_parameter, _state


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    affinity: float = 0.226
    qo: float = 160.0

    def __post_init__(self):
        k = _affinities(self.K, allow_zero=True)
        object.__setattr__(self, "K", k)
        object.__setattr__(self, "qm", _species_parameter(self.qm, k.size, "qm"))

    @property
    def nc(self):
        return self.K.size

    def _slope(self, salt, pH, shape):
        charge = 2.826*np.broadcast_to(pH, shape) - 19.77
        return self.affinity * self.qo**charge * np.broadcast_to(salt, shape)**-charge

    def q_eq(self, c, salt, pH):
        c = _state(c, self.nc, "c")
        return c * self._slope(salt, pH, c.shape)

    def c_eq(self, q, salt, pH):
        q = _state(q, self.nc, "q")
        return q / self._slope(salt, pH, q.shape)
