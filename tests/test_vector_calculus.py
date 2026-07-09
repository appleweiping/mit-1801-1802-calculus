"""Numeric-vs-analytic checks for vector-calculus operators (18.02 U2/U3/U4)."""

import numpy as np
import pytest

from calculus import vector_calculus as V


def test_gradient_quadratic():
    f = lambda p: p[0] ** 2 + p[1] ** 2 + p[2] ** 2
    g = V.gradient(f, [1.0, 2.0, 3.0])
    assert np.allclose(g, [2.0, 4.0, 6.0], atol=1e-6)


def test_gradient_mixed():
    f = lambda p: p[0] * p[1] + np.sin(p[0])
    g = V.gradient(f, [0.5, 2.0])
    assert np.allclose(g, [2.0 + np.cos(0.5), 0.5], atol=1e-6)


def test_directional_derivative():
    f = lambda p: p[0] ** 2 + p[1] ** 2 + p[2] ** 2
    d = V.directional_derivative(f, [1.0, 2.0, 3.0], [1.0, 1.0, 1.0])
    assert abs(d - 12.0 / np.sqrt(3)) < 1e-6


def test_laplacian():
    f = lambda p: p[0] ** 2 + p[1] ** 2 + p[2] ** 2
    assert abs(V.laplacian(f, [1.0, 2.0, 3.0]) - 6.0) < 1e-4
    # harmonic function: laplacian 0
    harmonic = lambda p: p[0] ** 2 - p[1] ** 2
    assert abs(V.laplacian(harmonic, [1.3, -0.7])) < 1e-4


def test_divergence():
    F = lambda p: np.array([p[0], p[1], p[2]])
    assert abs(V.divergence(F, [1.0, 2.0, 3.0]) - 3.0) < 1e-6
    G = lambda p: np.array([p[0] ** 2, p[1] ** 2, p[2] ** 2])
    assert abs(V.divergence(G, [1.0, 2.0, 3.0]) - (2 + 4 + 6)) < 1e-5


def test_curl_rotation_field():
    F = lambda p: np.array([-p[1], p[0], 0.0])
    assert np.allclose(V.curl(F, [1.0, 2.0, 3.0]), [0.0, 0.0, 2.0], atol=1e-6)


def test_curl_of_gradient_is_zero():
    # curl(grad phi) = 0 for phi = x*y*z  =>  F = (yz, xz, xy)
    F = lambda p: np.array([p[1] * p[2], p[0] * p[2], p[0] * p[1]])
    assert np.allclose(V.curl(F, [1.3, -0.7, 2.1]), [0, 0, 0], atol=1e-6)
    assert V.is_conservative(F, [1.3, -0.7, 2.1])


def test_rotation_field_not_conservative():
    F = lambda p: np.array([-p[1], p[0], 0.0])
    assert not V.is_conservative(F, [1.0, 1.0, 1.0])


def test_hessian_symmetric_and_correct():
    f = lambda p: p[0] ** 2 * p[1] + p[1] ** 3
    H = V.hessian(f, [1.0, 2.0])
    # f_xx = 2y, f_xy = 2x, f_yy = 6y
    expected = np.array([[4.0, 2.0], [2.0, 12.0]])
    assert np.allclose(H, expected, atol=1e-3)


def test_jacobian():
    F = lambda p: np.array([p[0] * p[1], p[0] + p[1]])
    J = V.jacobian(F, [2.0, 3.0])
    # [[y, x], [1, 1]] = [[3,2],[1,1]]
    assert np.allclose(J, [[3.0, 2.0], [1.0, 1.0]], atol=1e-6)
