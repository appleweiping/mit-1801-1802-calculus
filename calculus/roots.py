"""Root finding (MIT 18.01, Unit 2 -- Newton's method).

Bisection, secant and Newton's method, each returning both the root and the
iteration history so the quadratic convergence of Newton can be observed.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List, Optional

from .differentiation import central_difference


@dataclass
class RootResult:
    root: float
    iterations: int
    converged: bool
    history: List[float] = field(default_factory=list)
    residual: float = 0.0


def bisection(
    f: Callable[[float], float],
    a: float,
    b: float,
    tol: float = 1e-12,
    maxiter: int = 200,
) -> RootResult:
    """Bisection on a bracket [a, b] with f(a)*f(b) < 0."""
    fa, fb = f(a), f(b)
    if fa == 0.0:
        return RootResult(a, 0, True, [a], 0.0)
    if fb == 0.0:
        return RootResult(b, 0, True, [b], 0.0)
    if fa * fb > 0:
        raise ValueError("bisection requires a sign change on [a, b]")
    hist: List[float] = []
    c = a
    for i in range(1, maxiter + 1):
        c = 0.5 * (a + b)
        fc = f(c)
        hist.append(c)
        if abs(fc) < tol or 0.5 * (b - a) < tol:
            return RootResult(c, i, True, hist, abs(fc))
        if fa * fc < 0:
            b, fb = c, fc
        else:
            a, fa = c, fc
    return RootResult(c, maxiter, False, hist, abs(f(c)))


def secant(
    f: Callable[[float], float],
    x0: float,
    x1: float,
    tol: float = 1e-12,
    maxiter: int = 100,
) -> RootResult:
    """Secant method (Newton without an explicit derivative)."""
    f0, f1 = f(x0), f(x1)
    hist = [x0, x1]
    for i in range(1, maxiter + 1):
        denom = f1 - f0
        if denom == 0.0:
            break
        x2 = x1 - f1 * (x1 - x0) / denom
        hist.append(x2)
        if abs(x2 - x1) < tol or abs(f(x2)) < tol:
            return RootResult(x2, i, True, hist, abs(f(x2)))
        x0, f0 = x1, f1
        x1, f1 = x2, f(x2)
    return RootResult(x1, maxiter, False, hist, abs(f(x1)))


def newton(
    f: Callable[[float], float],
    x0: float,
    df: Optional[Callable[[float], float]] = None,
    tol: float = 1e-12,
    maxiter: int = 100,
    h: float = 1e-6,
) -> RootResult:
    """Newton's method x_{n+1} = x_n - f(x_n)/f'(x_n).

    If no analytic derivative ``df`` is supplied a central finite difference is
    used, giving a numeric-Jacobian Newton iteration. Convergence is quadratic
    near a simple root, which the returned history makes visible.
    """
    if df is None:
        df = lambda t: central_difference(f, t, h)
    x = x0
    hist = [x0]
    for i in range(1, maxiter + 1):
        fx = f(x)
        dfx = df(x)
        if dfx == 0.0:
            break
        x_new = x - fx / dfx
        hist.append(x_new)
        if abs(x_new - x) < tol or abs(f(x_new)) < tol:
            return RootResult(x_new, i, True, hist, abs(f(x_new)))
        x = x_new
    return RootResult(x, maxiter, False, hist, abs(f(x)))
