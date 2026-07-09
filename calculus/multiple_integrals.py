"""Multiple integrals (MIT 18.02, Unit 3 & Unit 4).

Double and triple integrals over rectangular boxes (tensor-product Simpson) and
over general Type-I regions with variable inner limits, plus Monte-Carlo
integration with a reported standard error. Monte-Carlo shines exactly where
tensor grids struggle: awkward regions and higher dimensions.

The tensor rules build a Simpson weight matrix/cube and evaluate the integrand
on a meshgrid, so ``f`` must accept numpy arrays (be vectorized). For genuinely
point-wise integrands wrap them with ``numpy.vectorize`` before passing in.
"""

from __future__ import annotations

from typing import Callable, Sequence, Tuple

import numpy as np

from .integration import simpson_weights


def double_integral_rect(
    f: Callable[..., np.ndarray],
    xa: float,
    xb: float,
    ya: float,
    yb: float,
    nx: int = 200,
    ny: int = 200,
) -> float:
    """Integrate f(x, y) over the rectangle [xa, xb] x [ya, yb] with a
    tensor-product Simpson rule."""
    wx, nx = simpson_weights(nx)
    wy, ny = simpson_weights(ny)
    x = np.linspace(xa, xb, nx + 1)
    y = np.linspace(ya, yb, ny + 1)
    hx = (xb - xa) / nx
    hy = (yb - ya) / ny
    X, Y = np.meshgrid(x, y, indexing="ij")
    Z = f(X, Y)
    W = np.outer(wx, wy)
    return float(hx * hy / 9.0 * np.sum(W * Z))


def double_integral_region(
    f: Callable[..., np.ndarray],
    xa: float,
    xb: float,
    ylo: Callable[[np.ndarray], np.ndarray],
    yhi: Callable[[np.ndarray], np.ndarray],
    nx: int = 200,
    ny: int = 200,
) -> float:
    """Integrate over a Type-I region {xa<=x<=xb, ylo(x)<=y<=yhi(x)}.

    Uses the substitution y = ylo(x) + (yhi(x)-ylo(x)) s, s in [0,1], turning the
    x-dependent inner limits into a rectangle in (x, s) with Jacobian span(x).
    ``ylo``/``yhi`` must accept a numpy array of x-values.
    """
    wx, nx = simpson_weights(nx)
    ws, ny = simpson_weights(ny)
    x = np.linspace(xa, xb, nx + 1)
    s = np.linspace(0.0, 1.0, ny + 1)
    hx = (xb - xa) / nx
    hs = 1.0 / ny
    lo = np.asarray(ylo(x), dtype=float)
    hi = np.asarray(yhi(x), dtype=float)
    span = hi - lo
    X, S = np.meshgrid(x, s, indexing="ij")
    Y = lo[:, None] + span[:, None] * S
    Z = f(X, Y) * span[:, None]
    W = np.outer(wx, ws)
    return float(hx * hs / 9.0 * np.sum(W * Z))


def triple_integral_box(
    f: Callable[..., np.ndarray],
    xa: float,
    xb: float,
    ya: float,
    yb: float,
    za: float,
    zb: float,
    nx: int = 40,
    ny: int = 40,
    nz: int = 40,
) -> float:
    """Integrate f(x, y, z) over an axis-aligned box with tensor Simpson."""
    wx, nx = simpson_weights(nx)
    wy, ny = simpson_weights(ny)
    wz, nz = simpson_weights(nz)
    x = np.linspace(xa, xb, nx + 1)
    y = np.linspace(ya, yb, ny + 1)
    z = np.linspace(za, zb, nz + 1)
    hx = (xb - xa) / nx
    hy = (yb - ya) / ny
    hz = (zb - za) / nz
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    V = f(X, Y, Z)
    W = wx[:, None, None] * wy[None, :, None] * wz[None, None, :]
    return float(hx * hy * hz / 27.0 * np.sum(W * V))


def monte_carlo_integral(
    f: Callable[..., np.ndarray],
    bounds: Sequence[Tuple[float, float]],
    n: int = 200_000,
    seed: int = 0,
) -> Tuple[float, float]:
    """Monte-Carlo estimate of the integral of f over the box ``bounds``.

    ``f`` is called ``f(*samples.T)`` (i.e. f(x), f(x, y), f(x, y, z), ...).
    Returns (estimate, standard_error).
    """
    rng = np.random.default_rng(seed)
    bounds = np.asarray(bounds, dtype=float)
    dim = bounds.shape[0]
    volume = float(np.prod(bounds[:, 1] - bounds[:, 0]))
    samples = rng.uniform(bounds[:, 0], bounds[:, 1], size=(n, dim))
    vals = np.asarray(f(*samples.T), dtype=float)
    mean = vals.mean()
    estimate = volume * mean
    stderr = volume * vals.std(ddof=1) / np.sqrt(n)
    return float(estimate), float(stderr)


def monte_carlo_volume(
    indicator: Callable[..., np.ndarray],
    bounds: Sequence[Tuple[float, float]],
    n: int = 400_000,
    seed: int = 0,
) -> Tuple[float, float]:
    """Volume (or area) of the region where ``indicator(*coords)`` is True inside
    the bounding box, by Monte-Carlo hit-or-miss. Returns (volume, standard_error)."""
    rng = np.random.default_rng(seed)
    bounds = np.asarray(bounds, dtype=float)
    dim = bounds.shape[0]
    box_vol = float(np.prod(bounds[:, 1] - bounds[:, 0]))
    samples = rng.uniform(bounds[:, 0], bounds[:, 1], size=(n, dim))
    inside = np.asarray(indicator(*samples.T), dtype=bool)
    p = inside.mean()
    volume = box_vol * p
    stderr = box_vol * np.sqrt(p * (1.0 - p) / n)
    return float(volume), float(stderr)
