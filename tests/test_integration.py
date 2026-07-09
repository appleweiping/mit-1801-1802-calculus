"""Numeric-vs-analytic checks for 1-D integration (18.01 U3-U4)."""

import numpy as np
import pytest

from calculus import integration as I


@pytest.mark.parametrize(
    "f, a, b, exact",
    [
        (lambda x: x ** 2, 0.0, 1.0, 1.0 / 3.0),
        (np.sin, 0.0, np.pi, 2.0),
        (np.exp, 0.0, 1.0, np.e - 1.0),
        (lambda x: 4.0 / (1.0 + x ** 2), 0.0, 1.0, np.pi),
        (lambda x: 1.0 / x, 1.0, np.e, 1.0),
    ],
)
def test_simpson_matches_analytic(f, a, b, exact):
    assert abs(I.simpson(f, a, b, 1000) - exact) < 1e-8


def test_simpson_exact_for_cubics():
    # Simpson integrates cubics exactly regardless of n
    f = lambda x: 2 * x ** 3 - x ** 2 + 3 * x - 1
    exact = 0.5 - 1.0 / 3.0 + 1.5 - 1.0  # int_0^1
    assert abs(I.simpson(f, 0.0, 1.0, 2) - exact) < 1e-13


def test_quadrature_error_ordering():
    exact = np.e - 1.0
    n = 32
    e_left = abs(I.riemann_sum(np.exp, 0, 1, n, "left") - exact)
    e_mid = abs(I.riemann_sum(np.exp, 0, 1, n, "midpoint") - exact)
    e_simp = abs(I.simpson(np.exp, 0, 1, n) - exact)
    assert e_simp < e_mid < e_left


def test_adaptive_simpson():
    assert abs(I.adaptive_simpson(lambda x: 4 / (1 + x ** 2), 0, 1, 1e-12) - np.pi) < 1e-11


def test_arc_length_catenary():
    # y = cosh x, y' = sinh x; arc length on [0,1] = sinh(1)
    assert abs(I.arc_length(np.sinh, 0.0, 1.0, 4000) - np.sinh(1.0)) < 1e-6


def test_arc_length_straight_line():
    # y = 3x on [0,1]: length sqrt(1+9)
    val = I.arc_length(lambda x: 3.0 * np.ones_like(x), 0.0, 1.0, 100)
    assert abs(val - np.sqrt(10.0)) < 1e-10


def test_surface_of_revolution_cone():
    # revolve y = x on [0,1] about x-axis: lateral area pi * r * slant = pi*sqrt(2)
    val = I.surface_of_revolution_area(
        lambda x: x, lambda x: np.ones_like(x), 0.0, 1.0, "x", 4000
    )
    assert abs(val - np.pi * np.sqrt(2)) < 1e-6


def test_convergence_order_simpson():
    ns = np.array([8, 16, 32, 64])
    _, errs = I.convergence_table(np.exp, 0, 1, np.e - 1, ns, "simpson")
    # halving h should cut Simpson error by ~16x -> log2 ratio near 4
    rates = np.log2(errs[:-1] / errs[1:])
    assert np.all(rates > 3.5)
