"""User-supplied interpolated isotherm (original catalogue case 7)."""
from dataclasses import dataclass


@dataclass(frozen=True, eq=False)
class Isotherm:
    K: object
    qm: object
    forward: object
    inverse: object

    def q_eq(self, c, salt, pH=None):
        return self.forward(salt, c) if pH is None else self.forward(salt, c, pH)

    pore_q_eq = q_eq

    def c_eq(self, q, salt, pH=None):
        return self.inverse(salt, q) if pH is None else self.inverse(salt, q, pH)

    def pore_c_eq(self, c, q, salt, pH=None):
        return self.c_eq(q, salt, pH)
