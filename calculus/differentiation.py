"""Numerical differentiation (MIT 18.01, Unit 1).

Finite-difference approximations to the derivative, with the truncation-error
orders that the definitions in 18.01 predict:

* forward / backward difference   -> error O(h)
* central difference              -> error O(h^2)
* central second difference       -> error O(h^2)
* Richardson extrapolation        -> error O(h^4) from two central estimates

All functions take a plain Python/numpy scalar function ``f`` and a point ``x``.
"""

from __future__ import annotations

from typing import Callable

import numpy as np


def forward_difference(f: Callable[[float], float], x: float, h: float = 1e-5) -> float:
    """(f(x+h) - f(x)) / h -- first order accurate."""
    return (f(x + h) - f(x)) / h


def backward_difference(f: Callable[[float], float], x: float, h: float = 1e-5) -> float:
    """(f(x) - f(x-h)) / h -- first order accurate."""
    return (f(x) - f(x - h)) / h


def central_difference(f: Callable[[float], float], x: float, h: float = 1e-5) -> float:
    """(f(x+h) - f(x-h)) / (2h) -- second order accurate.

    This is the symmetric-difference quotient; its leading error term is
    -f'''(x) h^2 / 6, so halving h cuts the error by ~4x.
    """
    return (f(x + h) - f(x - h)) / (2.0 * h)


def second_derivative(f: Callable[[float], float], x: float, h: float = 1e-4) -> float:
    """(f(x+h) - 2 f(x) + f(x-h)) / h^2 -- second order accurate second derivative."""
    return (f(x + h) - 2.0 * f(x) + f(x - h)) / (h * h)


def richardson_derivative(
    f: Callable[[float], float], x: float, h: float = 1e-2
) -> float:
    """Richardson extrapolation of the central difference.

    D(h) is O(h^2) accurate with a leading even-power error expansion, so the
    combination (4 D(h/2) - D(h)) / 3 cancels the h^2 term and is O(h^4).
    """
    d_h = central_difference(f, x, h)
    d_h2 = central_difference(f, x, h / 2.0)
    return (4.0 * d_h2 - d_h) / 3.0


def nth_derivative(
    f: Callable[[float], float], x: float, n: int, h: float = 1e-2
) -> float:
    """n-th derivative via the central finite-difference stencil.

    Uses the symmetric binomial stencil
        f^{(n)}(x) ~= h^{-n} sum_{k=0}^{n} (-1)^k C(n,k) f(x + (n/2 - k) h).
    Accurate to O(h^2). Intended for small n (used to recover Taylor
    coefficients f^{(n)}(x0)/n! for demonstration).
    """
    if n < 0:
        raise ValueError("n must be >= 0")
    if n == 0:
        return f(x)
    from math import comb

    total = 0.0
    for k in range(n + 1):
        coeff = (-1) ** k * comb(n, k)
        total += coeff * f(x + (n / 2.0 - k) * h)
    return total / (h ** n)


def derivative_convergence(
    f: Callable[[float], float],
    x: float,
    exact: float,
    hs,
    method: str = "central",
):
    """Return arrays (hs, abs_errors) for a chosen difference method.

    Handy for verifying the O(h) vs O(h^2) convergence rates empirically.
    """
    fn = {
        "forward": forward_difference,
        "backward": backward_difference,
        "central": central_difference,
        "richardson": richardson_derivative,
    }[method]
    hs = np.asarray(hs, dtype=float)
    errs = np.array([abs(fn(f, x, h) - exact) for h in hs])
    return hs, errs
