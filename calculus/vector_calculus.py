"""Vector calculus differential operators (MIT 18.02, Unit 2 & Unit 4).

Numerical gradient, Jacobian, Hessian, directional derivative, Laplacian for
scalar/vector fields on R^n, and the R^3 operators divergence and curl. All are
central-difference based, hence O(h^2) accurate, and are checked against fields
with known closed-form operators in the tests.

Conventions
-----------
* A scalar field is ``f(p)`` with ``p`` a length-n array, returning a float.
* A vector field is ``F(p)`` returning a length-m array.
"""

from __future__ import annotations

from typing import Callable

import numpy as np


def gradient(f: Callable[[np.ndarray], float], p, h: float = 1e-6) -> np.ndarray:
    """grad f = (df/dx_1, ..., df/dx_n) by central differences."""
    p = np.asarray(p, dtype=float)
    n = p.size
    g = np.zeros(n)
    for i in range(n):
        e = np.zeros(n)
        e[i] = h
        g[i] = (f(p + e) - f(p - e)) / (2.0 * h)
    return g


def jacobian(F: Callable[[np.ndarray], np.ndarray], p, h: float = 1e-6) -> np.ndarray:
    """Jacobian matrix J[i, j] = dF_i/dx_j of a vector field F: R^n -> R^m."""
    p = np.asarray(p, dtype=float)
    n = p.size
    f0 = np.asarray(F(p), dtype=float)
    m = f0.size
    J = np.zeros((m, n))
    for j in range(n):
        e = np.zeros(n)
        e[j] = h
        J[:, j] = (np.asarray(F(p + e)) - np.asarray(F(p - e))) / (2.0 * h)
    return J


def hessian(f: Callable[[np.ndarray], float], p, h: float = 1e-4) -> np.ndarray:
    """Hessian matrix H[i, j] = d^2 f / dx_i dx_j (symmetric second-order)."""
    p = np.asarray(p, dtype=float)
    n = p.size
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            ei = np.zeros(n); ei[i] = h
            ej = np.zeros(n); ej[j] = h
            fpp = f(p + ei + ej)
            fpm = f(p + ei - ej)
            fmp = f(p - ei + ej)
            fmm = f(p - ei - ej)
            H[i, j] = (fpp - fpm - fmp + fmm) / (4.0 * h * h)
    return H


def directional_derivative(
    f: Callable[[np.ndarray], float], p, u, h: float = 1e-6
) -> float:
    """Rate of change of f at p in direction u (u is normalized internally):
    D_u f = grad f . u_hat."""
    u = np.asarray(u, dtype=float)
    norm = np.linalg.norm(u)
    if norm == 0:
        raise ValueError("direction vector must be nonzero")
    u_hat = u / norm
    return float(gradient(f, p, h) @ u_hat)


def laplacian(f: Callable[[np.ndarray], float], p, h: float = 1e-4) -> float:
    """Laplacian = sum_i d^2 f / dx_i^2 (trace of the Hessian)."""
    p = np.asarray(p, dtype=float)
    n = p.size
    f0 = f(p)
    total = 0.0
    for i in range(n):
        e = np.zeros(n); e[i] = h
        total += (f(p + e) - 2.0 * f0 + f(p - e)) / (h * h)
    return float(total)


def divergence(F: Callable[[np.ndarray], np.ndarray], p, h: float = 1e-6) -> float:
    """div F = dF_1/dx_1 + ... + dF_n/dx_n (trace of the Jacobian)."""
    return float(np.trace(jacobian(F, p, h)))


def curl(F: Callable[[np.ndarray], np.ndarray], p, h: float = 1e-6) -> np.ndarray:
    """curl F for a 3-D vector field F: R^3 -> R^3.

    curl F = ( dF3/dy - dF2/dz , dF1/dz - dF3/dx , dF2/dx - dF1/dy ).
    """
    p = np.asarray(p, dtype=float)
    if p.size != 3:
        raise ValueError("curl is defined for 3-D fields")
    J = jacobian(F, p, h)
    return np.array(
        [
            J[2, 1] - J[1, 2],
            J[0, 2] - J[2, 0],
            J[1, 0] - J[0, 1],
        ]
    )


def is_conservative(
    F: Callable[[np.ndarray], np.ndarray], p, h: float = 1e-6, tol: float = 1e-6
) -> bool:
    """A smooth 3-D field is (locally) conservative iff curl F = 0."""
    return bool(np.linalg.norm(curl(F, p, h)) < tol)
