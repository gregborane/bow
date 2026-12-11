"""Numba kernels shared by spatial backends."""
import numpy as np
from numba import njit


@njit(cache=True)
def weno5_positive_faces(u, epsilon):
    """Positive-flow WENO faces for an axial-first array."""
    axial = u.shape[0]
    # Reverse-flow reconstruction passes ``u[::-1]``, which has negative
    # strides. Numba only supports reshape for contiguous arrays.
    contiguous = np.ascontiguousarray(u)
    flat = contiguous.reshape((axial, -1))
    face = np.empty((axial - 1, flat.shape[1]), dtype=u.dtype)
    for field in range(flat.shape[1]):
        for i in range(axial - 1):
            face[i, field] = flat[i, field]
        for i in (1, axial - 2):
            left = flat[i, field] - flat[i-1, field]
            right = flat[i+1, field] - flat[i, field]
            wl = (1.0/3.0) / (epsilon + left*left)**2
            wr = (2.0/3.0) / (epsilon + right*right)**2
            face[i, field] = (flat[i, field]
                + 0.5*(wl*left + wr*right)/(wl+wr))
        for i in range(2, axial - 2):
            a, b, c = flat[i-2, field], flat[i-1, field], flat[i, field]
            d, e = flat[i+1, field], flat[i+2, field]
            p0 = (2*a - 7*b + 11*c) / 6.0
            p1 = (-b + 5*c + 2*d) / 6.0
            p2 = (2*c + 5*d - e) / 6.0
            beta0 = (13.0/12.0)*(a-2*b+c)**2 + 0.25*(a-4*b+3*c)**2
            beta1 = (13.0/12.0)*(b-2*c+d)**2 + 0.25*(b-d)**2
            beta2 = (13.0/12.0)*(c-2*d+e)**2 + 0.25*(3*c-4*d+e)**2
            w0 = 0.1 / (epsilon+beta0)**2
            w1 = 0.6 / (epsilon+beta1)**2
            w2 = 0.3 / (epsilon+beta2)**2
            face[i, field] = (w0*p0+w1*p1+w2*p2)/(w0+w1+w2)
    return face.reshape((axial-1,) + u.shape[1:])


@njit(cache=True)
def radial_diffusion(u, diffusivity, surface_flux, radius, dr, faces, volumes):
    """Conservative spherical diffusion for (axial, radial, species)."""
    nz, nr, nc = u.shape
    rates = np.empty_like(u)
    for z in range(nz):
        for component in range(nc):
            outer = radius*radius*surface_flux[z, component]
            for radial in range(nr):
                if radial < nr-1:
                    inner = (-(u[z, radial+1, component]-u[z, radial, component])
                             / dr * diffusivity[component] * faces[radial]**2)
                else:
                    inner = 0.0
                rates[z, radial, component] = -(inner-outer)/volumes[radial]
                outer = inner
    return rates


@njit(cache=True)
def particle_interior(u, diffusivity, surface_flux, radius, dr, faces, volumes):
    rates = radial_diffusion(u, diffusivity, surface_flux, radius, dr, faces, volumes)
    combined = volumes[0] + volumes[1]
    for z in range(rates.shape[0]):
        for component in range(rates.shape[2]):
            rates[z, 1, component] = (rates[z, 0, component]*volumes[0]
                                      + rates[z, 1, component]*volumes[1]) / combined
    return rates[:, 1:]
