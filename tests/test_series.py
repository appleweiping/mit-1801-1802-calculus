"""Numeric-vs-analytic checks for Taylor series (18.01 U5)."""

import numpy as np
import pytest

from calculus import series as S
from calculus import differentiation as D


def test_exp_series():
    assert abs(float(S.taylor_poly_eval(S.exp_coeffs(30), 0.0, 1.0)) - np.e) < 1e-12
    assert abs(float(S.taylor_poly_eval(S.exp_coeffs(30), 0.0, -1.0)) - 1 / np.e) < 1e-12


def test_sin_cos_series():
    for x in (0.5, 1.0, 2.0, -1.3):
        assert abs(float(S.taylor_poly_eval(S.sin_coeffs(25), 0.0, x)) - np.sin(x)) < 1e-10
        assert abs(float(S.taylor_poly_eval(S.cos_coeffs(25), 0.0, x)) - np.cos(x)) < 1e-10


def test_log1p_series_inside_radius():
    for x in (0.3, 0.5, -0.4):
        approx = float(S.taylor_poly_eval(S.log1p_coeffs(80), 0.0, x))
        assert abs(approx - np.log1p(x)) < 1e-8


def test_arctan_series():
    assert abs(float(S.taylor_poly_eval(S.arctan_coeffs(51), 0.0, 0.5)) - np.arctan(0.5)) < 1e-8


def test_geometric_and_binomial():
    x = 0.4
    assert abs(float(S.taylor_poly_eval(S.geometric_coeffs(60), 0.0, x)) - 1 / (1 - x)) < 1e-8
    # (1+x)^{1/2}
    approx = float(S.taylor_poly_eval(S.binomial_coeffs(0.5, 40), 0.0, x))
    assert abs(approx - np.sqrt(1 + x)) < 1e-8


def test_lagrange_remainder_bounds_actual_error():
    # e^x on [0,1]: |R_n| <= e/(n+1)!  must exceed the true error for all n
    for n in range(1, 12):
        approx = float(S.taylor_poly_eval(S.exp_coeffs(n), 0.0, 1.0))
        actual = abs(approx - np.e)
        bound = S.lagrange_remainder_bound(np.e, 1.0, 0.0, n)
        assert actual <= bound + 1e-15


def test_taylor_coeff_equals_derivative_over_factorial():
    # c_n = f^{(n)}(0)/n!, verified by finite-difference derivatives for f = exp
    from math import factorial
    coeffs = S.exp_coeffs(4)
    for n in range(1, 4):
        fd = D.nth_derivative(np.exp, 0.0, n, h=1e-2)
        assert abs(coeffs[n] - fd / factorial(n)) < 1e-3


def test_convergence_is_monotone_for_exp():
    orders = np.arange(1, 20)
    errs = S.convergence_errors(S.exp_coeffs, np.e, 1.0, orders)
    # error is non-increasing throughout (it eventually hits the machine-precision
    # floor where consecutive diffs become exactly 0)...
    assert np.all(np.diff(errs) <= 1e-16)
    # ...and strictly decreasing while still above that floor
    above_floor = errs > 1e-14
    assert np.all(np.diff(errs[above_floor]) < 0)
