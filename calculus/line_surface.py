"""Line and surface integrals + the integral theorems (MIT 18.02, Unit 3 & 4).

Scalar and vector line integrals along parametrized curves, scalar and flux
surface integrals over parametrized surfaces, and *numerical verifications* of
the three capstone theorems of 18.02:

    Green's theorem      oint_C (P dx + Q dy) = iint_R (Q_x - P_y) dA
    Divergence theorem   iint_S F . n dS      = iiint_V (div F) dV
    Stokes' theorem      oint_C F . dr        = iint_S (curl F) . n dS

Each ``*_check`` returns both sides so the caller can assert they agree.

Line/surface integrands are inherently point-wise (they use cross products,
norms, ...), so they are wrapped with ``numpy.vectorize`` before being handed to
the array-based quadrature helpers.
"""

from __future__ import annotations

from typing import Callable, Tuple

import numpy as np

from .integration import simpson
from .multiple_integrals import (
    double_integral_rect,
    double_integral_region,
    triple_integral_box,
)


# --------------------------------------------------------------------------- #
# Line integrals along r(t), t in [a, b]
# --------------------------------------------------------------------------- #

def _num_deriv_vec(r: Callable[[float], np.ndarray], t: float, h: float = 1e-6) -> np.ndarray:
    return (np.asarray(r(t + h), dtype=float) - np.asarray(r(t - h), dtype=float)) / (2.0 * h)


def line_integral_scalar(
    f: Callable[[np.ndarray], float],
    r: Callable[[float], np.ndarray],
    a: float,
    b: float,
    n: int = 2000,
) -> float:
    """integral_C f ds = integral_a^b f(r(t)) |r'(t)| dt."""

    def integrand(t):
        rt = np.asarray(r(t), dtype=float)
        speed = np.linalg.norm(_num_deriv_vec(r, t))
        return f(rt) * speed

    return simpson(np.vectorize(integrand), a, b, n)


def line_integral_vector(
    F: Callable[[np.ndarray], np.ndarray],
    r: Callable[[float], np.ndarray],
    a: float,
    b: float,
    n: int = 2000,
) -> float:
    """Work integral  integral_C F . dr = integral_a^b F(r(t)) . r'(t) dt."""

    def integrand(t):
        rt = np.asarray(r(t), dtype=float)
        rp = _num_deriv_vec(r, t)
        return float(np.asarray(F(rt), dtype=float) @ rp)

    return simpson(np.vectorize(integrand), a, b, n)


def green_theorem_check(
    P: Callable[[float, float], float],
    Q: Callable[[float, float], float],
    r: Callable[[float], np.ndarray],
    a: float,
    b: float,
    xa: float,
    xb: float,
    ylo: Callable[[np.ndarray], np.ndarray],
    yhi: Callable[[np.ndarray], np.ndarray],
    n: int = 4000,
    nx: int = 200,
    ny: int = 200,
) -> Tuple[float, float]:
    """Return (line_integral, double_integral) for Green's theorem.

    ``r(t)`` parametrizes the positively-oriented boundary C; the region R is
    the Type-I set {xa<=x<=xb, ylo(x)<=y<=yhi(x)}. The scalar curl (Q_x - P_y)
    is computed by central differences.
    """
    F = lambda p: np.array([P(p[0], p[1]), Q(p[0], p[1])])
    circulation = line_integral_vector(F, r, a, b, n)

    h = 1e-6

    def curl2d(x, y):
        Qx = (Q(x + h, y) - Q(x - h, y)) / (2 * h)
        Py = (P(x, y + h) - P(x, y - h)) / (2 * h)
        return Qx - Py

    area_integral = double_integral_region(
        np.vectorize(curl2d), xa, xb, ylo, yhi, nx, ny
    )
    return circulation, area_integral


# --------------------------------------------------------------------------- #
# Surface integrals over r(u, v), (u, v) in [ua, ub] x [va, vb]
# --------------------------------------------------------------------------- #

def _surface_normal(
    r: Callable[[float, float], np.ndarray], u: float, v: float, h: float = 1e-6
) -> np.ndarray:
    """Unnormalized normal r_u x r_v (its length is the area-element factor)."""
    ru = (np.asarray(r(u + h, v)) - np.asarray(r(u - h, v))) / (2.0 * h)
    rv = (np.asarray(r(u, v + h)) - np.asarray(r(u, v - h))) / (2.0 * h)
    return np.cross(ru, rv)


def surface_area(
    r: Callable[[float, float], np.ndarray],
    ua: float,
    ub: float,
    va: float,
    vb: float,
    nu: int = 120,
    nv: int = 120,
) -> float:
    """Area of the parametrized surface = iint |r_u x r_v| du dv."""
    return surface_integral_scalar(lambda p: 1.0, r, ua, ub, va, vb, nu, nv)


def surface_integral_scalar(
    f: Callable[[np.ndarray], float],
    r: Callable[[float, float], np.ndarray],
    ua: float,
    ub: float,
    va: float,
    vb: float,
    nu: int = 120,
    nv: int = 120,
) -> float:
    """iint_S f dS = iint f(r(u,v)) |r_u x r_v| du dv."""

    def integrand(u, v):
        pt = np.asarray(r(u, v), dtype=float)
        dS = np.linalg.norm(_surface_normal(r, u, v))
        return f(pt) * dS

    return double_integral_rect(np.vectorize(integrand), ua, ub, va, vb, nu, nv)


def flux_integral(
    F: Callable[[np.ndarray], np.ndarray],
    r: Callable[[float, float], np.ndarray],
    ua: float,
    ub: float,
    va: float,
    vb: float,
    nu: int = 120,
    nv: int = 120,
    orient: float = 1.0,
) -> float:
    """Flux iint_S F . n dS = iint F(r) . (r_u x r_v) du dv.

    ``orient`` = +/-1 flips the normal so the caller can select the outward one.
    """

    def integrand(u, v):
        pt = np.asarray(r(u, v), dtype=float)
        nrm = _surface_normal(r, u, v)
        return float(np.asarray(F(pt), dtype=float) @ nrm) * orient

    return double_integral_rect(np.vectorize(integrand), ua, ub, va, vb, nu, nv)


def divergence_theorem_check_box(
    F: Callable[[np.ndarray], np.ndarray],
    xa: float,
    xb: float,
    ya: float,
    yb: float,
    za: float,
    zb: float,
    n_face: int = 40,
    n_vol: int = 20,
) -> Tuple[float, float]:
    """Return (flux_through_box_surface, integral_of_div_over_box).

    The surface flux is the sum over the 6 outward-oriented faces of the box;
    the volume side integrates div F with a tensor-Simpson triple integral.
    """
    from .vector_calculus import divergence

    def face_flux(param, ua, ub, va, vb, outward_sign, axis):
        def integrand(u, v):
            pt = param(u, v)
            Fv = np.asarray(F(pt), dtype=float)
            return Fv[axis] * outward_sign

        return double_integral_rect(
            np.vectorize(integrand), ua, ub, va, vb, n_face, n_face
        )

    flux = 0.0
    # x = xb (+x) and x = xa (-x): integrate over (y, z)
    flux += face_flux(lambda y, z: np.array([xb, y, z]), ya, yb, za, zb, +1.0, 0)
    flux += face_flux(lambda y, z: np.array([xa, y, z]), ya, yb, za, zb, -1.0, 0)
    # y faces: integrate over (x, z)
    flux += face_flux(lambda x, z: np.array([x, yb, z]), xa, xb, za, zb, +1.0, 1)
    flux += face_flux(lambda x, z: np.array([x, ya, z]), xa, xb, za, zb, -1.0, 1)
    # z faces: integrate over (x, y)
    flux += face_flux(lambda x, y: np.array([x, y, zb]), xa, xb, ya, yb, +1.0, 2)
    flux += face_flux(lambda x, y: np.array([x, y, za]), xa, xb, ya, yb, -1.0, 2)

    def div_pt(x, y, z):
        return divergence(F, np.array([x, y, z]))

    div_integral = triple_integral_box(
        np.vectorize(div_pt),
        xa, xb, ya, yb, za, zb, n_vol, n_vol, n_vol,
    )
    return flux, div_integral


def stokes_theorem_check_disk(
    F: Callable[[np.ndarray], np.ndarray],
    radius: float = 1.0,
    z: float = 0.0,
    n: int = 4000,
    nu: int = 120,
    nv: int = 120,
) -> Tuple[float, float]:
    """Stokes on a flat disk of given ``radius`` in the plane Z = z, oriented
    upward (+z normal). Returns (boundary_circulation, curl_flux).

    Boundary C: the circle r(t) = (radius cos t, radius sin t, z).
    Surface S: the disk r(rho, theta) = (rho cos theta, rho sin theta, z).
    """
    from .vector_calculus import curl

    r_curve = lambda t: np.array([radius * np.cos(t), radius * np.sin(t), z])
    circulation = line_integral_vector(F, r_curve, 0.0, 2.0 * np.pi, n)

    r_surf = lambda rho, th: np.array([rho * np.cos(th), rho * np.sin(th), z])

    def curl_dot_n(p):
        # upward unit normal on the disk is +z_hat, area element handled by |r_u x r_v|
        return curl(F, p)[2]

    curl_flux = surface_integral_scalar(curl_dot_n, r_surf, 0.0, radius, 0.0, 2.0 * np.pi, nu, nv)
    return circulation, curl_flux
