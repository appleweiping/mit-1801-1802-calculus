"""Taylor series (MIT 18.01, Unit 5 -- Exploring the Infinite).

Analytic Taylor coefficients for the standard elementary functions, evaluation
of truncated Taylor polynomials, Lagrange remainder bounds, and helpers to
watch convergence and error decay.

We use the *analytic* coefficient formulas (exact rationals via factorials)
rather than finite-differencing high derivatives, so the series themselves carry
no numerical noise; the finite-difference route is available in
``differentiation.nth_derivative`` and is cross-checked in the demos.
"""

from __future__ import annotations

from math import comb, factorial
from typing import Callable, List

import numpy as np


def taylor_poly_eval(coeffs: List[float], x0: float, x):
    """Evaluate sum_k coeffs[k] (x - x0)^k by Horner's method."""
    x = np.asarray(x, dtype=float)
    result = np.zeros_like(x)
    for c in reversed(coeffs):
        result = result * (x - x0) + c
    return result


# --- analytic coefficient generators, all expanded about x0 = 0 unless noted ---

def exp_coeffs(order: int) -> List[float]:
    """e^x = sum x^k / k!."""
    return [1.0 / factorial(k) for k in range(order + 1)]


def sin_coeffs(order: int) -> List[float]:
    """sin x = sum (-1)^m x^{2m+1}/(2m+1)!."""
    c = []
    for k in range(order + 1):
        if k % 2 == 0:
            c.append(0.0)
        else:
            m = (k - 1) // 2
            c.append((-1) ** m / factorial(k))
    return c


def cos_coeffs(order: int) -> List[float]:
    """cos x = sum (-1)^m x^{2m}/(2m)!."""
    c = []
    for k in range(order + 1):
        if k % 2 == 1:
            c.append(0.0)
        else:
            m = k // 2
            c.append((-1) ** m / factorial(k))
    return c


def log1p_coeffs(order: int) -> List[float]:
    """ln(1+x) = sum_{k>=1} (-1)^{k+1} x^k / k."""
    c = [0.0]
    for k in range(1, order + 1):
        c.append((-1) ** (k + 1) / k)
    return c


def arctan_coeffs(order: int) -> List[float]:
    """arctan x = sum_{m>=0} (-1)^m x^{2m+1}/(2m+1)."""
    c = []
    for k in range(order + 1):
        if k % 2 == 0:
            c.append(0.0)
        else:
            m = (k - 1) // 2
            c.append((-1) ** m / k)
    return c


def geometric_coeffs(order: int) -> List[float]:
    """1/(1-x) = sum x^k."""
    return [1.0] * (order + 1)


def binomial_coeffs(p: float, order: int) -> List[float]:
    """(1+x)^p = sum C(p,k) x^k, generalized binomial coefficients."""
    c = [1.0]
    term = 1.0
    for k in range(1, order + 1):
        term *= (p - (k - 1)) / k
        c.append(term)
    return c


def lagrange_remainder_bound(
    max_deriv: float, x: float, x0: float, order: int
) -> float:
    """Lagrange form remainder bound |R_n| <= M |x-x0|^{n+1} / (n+1)!, where
    ``max_deriv`` = M is a bound on |f^{(n+1)}| on the interval and ``order`` = n
    is the degree of the retained Taylor polynomial."""
    n = order
    return max_deriv * abs(x - x0) ** (n + 1) / factorial(n + 1)


def convergence_errors(
    coeffs_fn: Callable[[int], List[float]],
    exact: float,
    x: float,
    orders,
    x0: float = 0.0,
) -> np.ndarray:
    """Absolute error |P_n(x) - exact| as the truncation ``order`` grows."""
    errs = []
    for n in orders:
        c = coeffs_fn(int(n))
        errs.append(abs(float(taylor_poly_eval(c, x0, x)) - exact))
    return np.array(errs)
