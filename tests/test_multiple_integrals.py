"""Numeric-vs-analytic checks for multiple integrals & Monte-Carlo (18.02 U3-U4)."""

import numpy as np
import pytest

from calculus import multiple_integrals as M


def test_double_integral_rectangle():
    val = M.double_integral_rect(lambda x, y: x + y, 0, 1, 0, 1, 50, 50)
    assert abs(val - 1.0) < 1e-10


def test_double_integral_product():
    # int_0^1 int_0^2 x*y dy dx = (1/2)(2) = 1
    val = M.double_integral_rect(lambda x, y: x * y, 0, 1, 0, 2, 40, 40)
    assert abs(val - 1.0) < 1e-10


def test_double_integral_region_triangle():
    # region 0<=x<=1, 0<=y<=x; integrate 1 -> area 1/2
    val = M.double_integral_region(
        lambda x, y: np.ones_like(x), 0, 1, lambda x: np.zeros_like(x), lambda x: x
    )
    assert abs(val - 0.5) < 1e-9
    # integrate x*y over the triangle -> 1/24? check: int_0^1 int_0^x x y dy dx
    #   = int_0^1 x * x^2/2 dx = 1/8 * ... = int x^3/2 = 1/8
    val2 = M.double_integral_region(
        lambda x, y: x * y, 0, 1, lambda x: np.zeros_like(x), lambda x: x
    )
    assert abs(val2 - 1.0 / 8.0) < 1e-9


def test_triple_integral_box():
    val = M.triple_integral_box(lambda x, y, z: x * y * z, 0, 1, 0, 1, 0, 1, 20, 20, 20)
    assert abs(val - 0.125) < 1e-10
    vol = M.triple_integral_box(lambda x, y, z: np.ones_like(x), 0, 2, 0, 3, 0, 4, 4, 4, 4)
    assert abs(vol - 24.0) < 1e-9


def test_monte_carlo_integral_within_stderr():
    est, se = M.monte_carlo_integral(lambda x, y: x + y, [(0, 1), (0, 1)], 400_000, 0)
    assert abs(est - 1.0) < 5 * se
    assert se < 1e-2


def test_monte_carlo_disk_area():
    area, se = M.monte_carlo_volume(
        lambda x, y: x ** 2 + y ** 2 <= 1.0, [(-1, 1), (-1, 1)], 1_000_000, 0
    )
    assert abs(area - np.pi) < 5 * se


def test_monte_carlo_ball_volume():
    vol, se = M.monte_carlo_volume(
        lambda x, y, z: x ** 2 + y ** 2 + z ** 2 <= 1.0,
        [(-1, 1), (-1, 1), (-1, 1)], 2_000_000, 0,
    )
    assert abs(vol - 4.0 / 3.0 * np.pi) < 5 * se


def test_monte_carlo_stderr_shrinks_with_N():
    _, se_small = M.monte_carlo_integral(lambda x, y: x * y, [(0, 1), (0, 1)], 10_000, 1)
    _, se_big = M.monte_carlo_integral(lambda x, y: x * y, [(0, 1), (0, 1)], 1_000_000, 1)
    # 100x samples -> ~10x smaller stderr
    assert se_big < se_small / 5.0
