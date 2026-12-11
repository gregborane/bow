"""
Boundary concentrations are supplied by the kinetic model. Reuse BOW's
central axial and conservative spherical diffusion operators (SI units).
"""
from importlib import import_module

import numpy as np

from bow.Col_Simulation.solvers._kernels import weno5_positive_faces

FiniteDifferences = import_module(".1_finite_difference_method", __package__).SpatialOperators


class SpatialOperators(FiniteDifferences):
    local_three_point = False
    axial_radius = 3

    def __init__(self, z, r, epsilon=1e-12):
        super().__init__(z, r)
        if not np.isscalar(epsilon) or not np.isfinite(epsilon) or epsilon <= 0:
            raise ValueError("WENO epsilon must be positive and finite")
        self.epsilon = float(epsilon)

    def _positive_faces(self, u):
        """Faces between nodes, ordered upstream to downstream.

        Reduce WENO5 to WENO3, then to upwind, as boundary stencils shrink.
        Each interior control volume shares both face values with its neighbors.
        """
        return weno5_positive_faces(u, self.epsilon)

    def first(self, u, velocity):
        """Return dc/dz for a finite scalar velocity, along axis 0 only."""
        u = np.asarray(u, dtype=float)
        if u.ndim == 0 or u.shape[0] != self.z.size:
            raise ValueError("Expected one concentration per axial node on axis 0")
        if np.ndim(velocity) or not np.isfinite(velocity):
            raise ValueError("Expected a spatially constant finite scalar velocity")
        faces = self._positive_faces(u) if velocity >= 0 else self._positive_faces(u[::-1])[::-1]
        interior = np.diff(faces, axis=0) / self.dz
        return np.concatenate(((u[1:2]-u[:1])/self.dz, interior,
                               (u[-1:]-u[-2:-1])/self.dz))

    def second(self, u):
        """Second-order central interiors and one-sided four-node endpoints."""
        u = np.asarray(u, dtype=float)
        interior = np.diff(u, n=2, axis=0)
        left = 2*u[:1] - 5*u[1:2] + 4*u[2:3] - u[3:4]
        right = 2*u[-1:] - 5*u[-2:-1] + 4*u[-3:-2] - u[-4:-3]
        return np.concatenate((left, interior, right)) / self.dz**2

    def flux_derivative(self, u, velocity):
        """Return d(velocity*c)/dz for spatially constant velocity."""
        return velocity * self.first(u, velocity)
