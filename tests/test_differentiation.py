"""Numeric-vs-analytic checks for differentiation and root finding (18.01 U1-U2)."""

import numpy as np
import pytest

from calculus import differentiation as D
from calculus import roots


@pytest.mark.parametrize(
    "f, df, x",
    [
        (np.sin, np.cos, 1.0),
        (np.exp, np.exp, 0.7),
        (lambda x: x ** 3, lambda x: 3 * x ** 2, 2.0),
        (np.tan, lambda x: 1 / np.cos(x) ** 2, 0.4),
    ],
)
def test_central_difference_matches_analytic(f, df, x):
    assert abs(D.central_difference(f, x) - df(x)) < 1e-6


def test_central_beats_forward_order():
    # central difference (O(h^2)) is far more accurate than forward (O(h)) at same h
    h = 1e-3
    exact = np.cos(1.0)
    e_fwd = abs(D.forward_difference(np.sin, 1.0, h) - exact)
    e_cen = abs(D.central_difference(np.sin, 1.0, h) - exact)
    assert e_cen < e_fwd / 100.0


def test_richardson_high_accuracy():
    assert abs(D.richardson_derivative(np.sin, 1.0, 1e-2) - np.cos(1.0)) < 1e-9


def test_second_derivative():
    assert abs(D.second_derivative(lambda x: x ** 3, 2.0) - 12.0) < 1e-4
    assert abs(D.second_derivative(np.sin, 0.5) - (-np.sin(0.5))) < 1e-5


def test_nth_derivative():
    assert abs(D.nth_derivative(lambda x: x ** 4, 1.0, 4, h=1e-2) - 24.0) < 1e-4
    assert abs(D.nth_derivative(np.exp, 0.0, 3, h=1e-2) - 1.0) < 1e-3


def test_newton_sqrt2_quadratic():
    r = roots.newton(lambda x: x * x - 2.0, 1.0)
    assert r.converged
    assert abs(r.root - np.sqrt(2)) < 1e-12
    # quadratic: reaches machine precision in very few steps
    assert r.iterations <= 6


def test_newton_numeric_derivative():
    # no analytic derivative supplied -> uses finite differences
    r = roots.newton(lambda x: np.cos(x) - x, 0.5)
    assert r.converged
    assert abs(np.cos(r.root) - r.root) < 1e-9


def test_bisection_and_secant_agree():
    rb = roots.bisection(lambda x: x * x - 2.0, 0.0, 2.0)
    rs = roots.secant(lambda x: x * x - 2.0, 0.0, 2.0)
    assert abs(rb.root - np.sqrt(2)) < 1e-9
    assert abs(rs.root - np.sqrt(2)) < 1e-9
    # Newton/secant need far fewer iterations than bisection
    assert rs.iterations < rb.iterations


def test_bisection_requires_sign_change():
    with pytest.raises(ValueError):
        roots.bisection(lambda x: x * x + 1.0, 0.0, 2.0)
