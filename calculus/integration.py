"""Numerical integration (MIT 18.01, Unit 3 & Unit 4).

Riemann sums (left / right / midpoint), the trapezoid rule, Simpson's rule,
and an adaptive Simpson quadrature -- plus the two 18.01 geometric applications
that are integrals in disguise: arc length and the area of a surface of
revolution.

Error orders (composite rules, n subintervals of a smooth integrand):
    left/right Riemann   O(h)      h = (b-a)/n
    midpoint / trapezoid O(h^2)
    Simpson              O(h^4)    (exact for cubics)
"""

from __future__ import annotations

from typing import Callable, Tuple

import numpy as np


def simpson_weights(n: int) -> Tuple[np.ndarray, int]:
    """Composite Simpson weight vector [1,4,2,4,...,4,1] of length n+1.

    ``n`` is forced even and the (possibly incremented) value is returned so the
    caller can build a matching node grid.
    """
    if n % 2 == 1:
        n += 1
    w = np.ones(n + 1)
    w[1:-1:2] = 4.0
    w[2:-1:2] = 2.0
    return w, n


def riemann_sum(
    f: Callable[[float], float],
    a: float,
    b: float,
    n: int = 1000,
    method: str = "midpoint",
) -> float:
    """Composite Riemann sum. method in {left, right, midpoint}."""
    x = np.linspace(a, b, n + 1)
    h = (b - a) / n
    if method == "left":
        return float(np.sum(f(x[:-1])) * h)
    if method == "right":
        return float(np.sum(f(x[1:])) * h)
    if method == "midpoint":
        mid = 0.5 * (x[:-1] + x[1:])
        return float(np.sum(f(mid)) * h)
    raise ValueError("method must be left, right or midpoint")


def trapezoid(f: Callable[[float], float], a: float, b: float, n: int = 1000) -> float:
    """Composite trapezoid rule."""
    x = np.linspace(a, b, n + 1)
    y = f(x)
    h = (b - a) / n
    return float(h * (0.5 * y[0] + np.sum(y[1:-1]) + 0.5 * y[-1]))


def simpson(f: Callable[[float], float], a: float, b: float, n: int = 1000) -> float:
    """Composite Simpson's rule. ``n`` is forced even (fits parabolas to pairs
    of panels); exact for polynomials up to degree 3."""
    w, n = simpson_weights(n)
    x = np.linspace(a, b, n + 1)
    h = (b - a) / n
    return float(h / 3.0 * np.sum(w * f(x)))


def _simpson_pair(f, a, b):
    c = 0.5 * (a + b)
    return (b - a) / 6.0 * (f(a) + 4.0 * f(c) + f(b)), c


def adaptive_simpson(
    f: Callable[[float], float],
    a: float,
    b: float,
    tol: float = 1e-10,
    maxdepth: int = 50,
) -> float:
    """Adaptive Simpson quadrature that refines only where the integrand is
    hard, using the standard Richardson error estimate |S2 - S1|/15."""
    whole, c = _simpson_pair(f, a, b)

    def recurse(a, b, whole, c, tol, depth):
        left, cl = _simpson_pair(f, a, c)
        right, cr = _simpson_pair(f, c, b)
        if depth <= 0 or abs(left + right - whole) <= 15.0 * tol:
            return left + right + (left + right - whole) / 15.0
        return recurse(a, c, left, cl, tol / 2.0, depth - 1) + recurse(
            c, b, right, cr, tol / 2.0, depth - 1
        )

    return float(recurse(a, b, whole, c, tol, maxdepth))


def arc_length(
    df: Callable[[float], float],
    a: float,
    b: float,
    n: int = 2000,
) -> float:
    """Arc length of y = f(x) on [a, b]:  integral of sqrt(1 + f'(x)^2) dx.

    Takes the derivative ``df`` directly (18.01 arc-length integrand).
    """
    integrand = lambda x: np.sqrt(1.0 + df(x) ** 2)
    return simpson(integrand, a, b, n)


def surface_of_revolution_area(
    f: Callable[[float], float],
    df: Callable[[float], float],
    a: float,
    b: float,
    axis: str = "x",
    n: int = 2000,
) -> float:
    """Area of the surface obtained by revolving y = f(x), x in [a, b].

    About the x-axis:  2*pi * integral f(x) sqrt(1 + f'(x)^2) dx.
    About the y-axis:  2*pi * integral x    sqrt(1 + f'(x)^2) dx.
    """
    if axis == "x":
        integrand = lambda x: 2.0 * np.pi * f(x) * np.sqrt(1.0 + df(x) ** 2)
    elif axis == "y":
        integrand = lambda x: 2.0 * np.pi * x * np.sqrt(1.0 + df(x) ** 2)
    else:
        raise ValueError("axis must be 'x' or 'y'")
    return simpson(integrand, a, b, n)


def convergence_table(
    f: Callable[[float], float],
    a: float,
    b: float,
    exact: float,
    ns,
    method: str = "simpson",
) -> Tuple[np.ndarray, np.ndarray]:
    """Return (ns, abs_errors) for a rule to check its empirical error order."""
    fn = {
        "left": lambda f, a, b, n: riemann_sum(f, a, b, n, "left"),
        "right": lambda f, a, b, n: riemann_sum(f, a, b, n, "right"),
        "midpoint": lambda f, a, b, n: riemann_sum(f, a, b, n, "midpoint"),
        "trapezoid": trapezoid,
        "simpson": simpson,
    }[method]
    ns = np.asarray(ns, dtype=int)
    errs = np.array([abs(fn(f, a, b, int(n)) - exact) for n in ns])
    return ns, errs
