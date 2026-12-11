"""Compiled kernels for equilibrium laws evaluated inside the ODE loop."""
import numpy as np
from numba import njit


@njit(cache=True)
def competitive_langmuir(c, affinity, capacity):
    flat = c.reshape((-1, c.shape[-1]))
    out = np.empty_like(flat)
    for point in range(flat.shape[0]):
        denominator = 1.0
        for component in range(flat.shape[1]):
            denominator += affinity[component] * flat[point, component]
        for component in range(flat.shape[1]):
            out[point, component] = (capacity[component] * affinity[component]
                                     * flat[point, component] / denominator)
    return out.reshape(c.shape)


@njit(cache=True)
def steric_pore_inverse(q, salt, affinity, charge, steric, ligand):
    q_flat = q.reshape((-1, q.shape[-1]))
    salt_flat = salt.reshape((-1, salt.shape[-1]))
    out = np.empty_like(q_flat)
    for point in range(q_flat.shape[0]):
        free = ligand
        for component in range(q_flat.shape[1]):
            free -= (charge[component] + steric[component]) * q_flat[point, component]
        for component in range(q_flat.shape[1]):
            out[point, component] = (q_flat[point, component] / affinity[component]
                                     * (salt_flat[point, component] / free) ** charge[component])
    return out.reshape(q.shape)


@njit(cache=True)
def modified_bet_forward(c, salt, a1, b1, c1, a2, b2, a3, b3, c3, porosity):
    flat = c.reshape((-1, c.shape[-1]))
    salt_flat = salt.reshape((-1, salt.shape[-1]))
    out = np.empty_like(flat)
    for point in range(flat.shape[0]):
        for component in range(flat.shape[1]):
            s = salt_flat[point, component]
            capacity = a1[component] / (1.0 + np.exp(b1[component] * (s-c1[component])))
            affinity = a2[component] * np.exp(-b2[component] * s)
            layer = a3[component] / (1.0 + np.exp(b3[component] * (s-c3[component]))) + 0.5
            value = flat[point, component]
            out[point, component] = (capacity * affinity * value
                / ((1.0 + affinity*value - value/layer) * (1.0-value/layer))
                + porosity*value)
    return out.reshape(c.shape)


@njit(cache=True)
def bilinear_langmuir_forward(c, affinity, capacity, beta):
    flat = c.reshape((-1, c.shape[-1]))
    out = np.empty_like(flat)
    for point in range(flat.shape[0]):
        denominator = 1.0
        for component in range(flat.shape[1]):
            denominator += affinity[component] * flat[point, component]
        for component in range(flat.shape[1]):
            value = flat[point, component]
            out[point, component] = (capacity[component] * affinity[component]
                                     * value / denominator + beta[component]*value)
    return out.reshape(c.shape)


@njit(cache=True)
def hic_pore_inverse(q, salt, ko, a, b, c, theta):
    q_flat = q.reshape((-1, q.shape[-1]))
    salt_flat = salt.reshape((-1, salt.shape[-1]))
    out = np.empty_like(q_flat)
    for point in range(q_flat.shape[0]):
        for component in range(q_flat.shape[1]):
            normalized = abs(salt_flat[point, component]) / 1000.0
            root = np.sqrt(normalized)
            slope = (ko[component] * np.exp(
                -b[component]*root/(1.0+c[component]*root) + a[component]*normalized
            )) / theta
            out[point, component] = q_flat[point, component] / slope
    return out.reshape(q.shape)
