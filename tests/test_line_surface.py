"""Numeric-vs-analytic checks for line/surface integrals and the integral
theorems: Green, divergence, Stokes (18.02 U3-U4)."""

import numpy as np
import pytest

from calculus import line_surface as L

TWO_PI = 2.0 * np.pi


def test_work_rotation_field_around_circle():
    F = lambda p: np.array([-p[1], p[0]])
    r = lambda t: np.array([np.cos(t), np.sin(t)])
    assert abs(L.line_integral_vector(F, r, 0.0, TWO_PI) - TWO_PI) < 1e-6


def test_conservative_field_zero_net_work():
    # F = grad(x^2 y) = (2xy, x^2); closed loop -> 0
    F = lambda p: np.array([2 * p[0] * p[1], p[0] ** 2])
    r = lambda t: np.array([2 * np.cos(t), np.sin(t)])
    assert abs(L.line_integral_vector(F, r, 0.0, TWO_PI)) < 1e-6


def test_scalar_line_integral_arclength():
    r = lambda t: np.array([np.cos(t), np.sin(t)])
    assert abs(L.line_integral_scalar(lambda p: 1.0, r, 0.0, TWO_PI) - TWO_PI) < 1e-6


def test_green_theorem_unit_disk():
    r = lambda t: np.array([np.cos(t), np.sin(t)])
    circ, area = L.green_theorem_check(
        lambda x, y: -y, lambda x, y: x, r, 0.0, TWO_PI,
        -1.0, 1.0,
        lambda x: -np.sqrt(np.clip(1 - x ** 2, 0, None)),
        lambda x: np.sqrt(np.clip(1 - x ** 2, 0, None)),
    )
    assert abs(circ - TWO_PI) < 1e-4
    # area side has vertical-tangent (sqrt) endpoints -> looser but still close
    assert abs(area - TWO_PI) < 2e-2
    assert abs(circ - area) < 2e-2


def test_sphere_surface_area():
    sphere = lambda u, v: np.array(
        [np.sin(u) * np.cos(v), np.sin(u) * np.sin(v), np.cos(u)]
    )
    area = L.surface_area(sphere, 0.0, np.pi, 0.0, TWO_PI, 120, 120)
    assert abs(area - 4 * np.pi) < 1e-3


def test_flux_radial_field_through_sphere():
    sphere = lambda u, v: np.array(
        [np.sin(u) * np.cos(v), np.sin(u) * np.sin(v), np.cos(u)]
    )
    F = lambda p: np.array([p[0], p[1], p[2]])
    flux = L.flux_integral(F, sphere, 0.0, np.pi, 0.0, TWO_PI, 120, 120)
    assert abs(flux - 4 * np.pi) < 1e-3


def test_divergence_theorem_box():
    F = lambda p: np.array([p[0], p[1], p[2]])  # div = 3
    flux, div_int = L.divergence_theorem_check_box(F, 0, 1, 0, 2, 0, 3)
    assert abs(flux - div_int) < 1e-6
    assert abs(flux - 3 * (1 * 2 * 3)) < 1e-6


def test_divergence_theorem_nonlinear_field():
    # F = (x^2, y^2, z^2); div = 2(x+y+z); over [0,1]^3 integral = 2*(1/2*3) = 3
    F = lambda p: np.array([p[0] ** 2, p[1] ** 2, p[2] ** 2])
    flux, div_int = L.divergence_theorem_check_box(F, 0, 1, 0, 1, 0, 1, 60, 30)
    assert abs(flux - div_int) < 1e-4
    assert abs(flux - 3.0) < 1e-4


def test_stokes_theorem_disk():
    F = lambda p: np.array([-p[1], p[0], 0.0])  # curl = (0,0,2)
    circ, curl_flux = L.stokes_theorem_check_disk(F, 1.0)
    assert abs(circ - TWO_PI) < 1e-5
    assert abs(curl_flux - TWO_PI) < 1e-4
    assert abs(circ - curl_flux) < 1e-4
