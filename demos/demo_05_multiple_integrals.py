"""Demo 05 -- Double / triple integrals & Monte-Carlo (MIT 18.02, U3A/U4A).

Verifies:
  * area of the unit disk via a Cartesian Type-I integral (slow: vertical
    tangents), via Monte-Carlo, and the exact value pi;
  * volume of the unit ball via a triple integral in Cartesian coordinates and
    via Monte-Carlo (both -> 4pi/3);
  * a 2-D Gaussian integral over a large box -> pi;
  * Monte-Carlo error decays like 1/sqrt(N).

Figures: Monte-Carlo hit/miss scatter for the disk; error-vs-N (1/sqrt N) curve.

Outputs: results/multiple_integrals.json, two figures.
"""

from __future__ import annotations

import numpy as np

from _util import banner, save_json, savefig
from calculus import multiple_integrals as M


def main():
    banner("Demo 05: multiple integrals & Monte-Carlo (18.02 Units 3-4)")
    out = {}

    # --- unit-disk area three ways ---
    cart = M.double_integral_region(
        lambda x, y: np.ones_like(x), -1.0, 1.0,
        lambda x: -np.sqrt(np.clip(1 - x ** 2, 0, None)),
        lambda x: np.sqrt(np.clip(1 - x ** 2, 0, None)),
        800, 800,
    )
    mc_area, mc_area_se = M.monte_carlo_volume(
        lambda x, y: x ** 2 + y ** 2 <= 1.0, [(-1, 1), (-1, 1)], 1_000_000, 0
    )
    out["unit_disk_area"] = {
        "cartesian_typeI": float(cart),
        "monte_carlo": float(mc_area), "monte_carlo_stderr": float(mc_area_se),
        "exact_pi": float(np.pi),
        "cartesian_abs_err": float(abs(cart - np.pi)),
        "monte_carlo_abs_err": float(abs(mc_area - np.pi)),
    }
    print(f"  disk area: Cartesian={cart:.6f} (err {abs(cart-np.pi):.1e}),"
          f" MC={mc_area:.4f}+/-{mc_area_se:.4f}, exact={np.pi:.6f}")

    # --- rectangle sanity: int_[0,1]^2 (x + y) = 1 ---
    r1 = M.double_integral_rect(lambda x, y: x + y, 0, 1, 0, 1, 100, 100)
    out["int_x_plus_y_unit_square"] = {"numeric": float(r1), "exact": 1.0}

    # --- unit-ball volume: triple integral + Monte-Carlo ---
    tri = M.triple_integral_box(
        lambda x, y, z: (x ** 2 + y ** 2 + z ** 2 <= 1.0).astype(float),
        -1, 1, -1, 1, -1, 1, 120, 120, 120,
    )
    mc_vol, mc_vol_se = M.monte_carlo_volume(
        lambda x, y, z: x ** 2 + y ** 2 + z ** 2 <= 1.0,
        [(-1, 1), (-1, 1), (-1, 1)], 2_000_000, 0,
    )
    exact_vol = 4.0 / 3.0 * np.pi
    out["unit_ball_volume"] = {
        "triple_integral_indicator": float(tri),
        "monte_carlo": float(mc_vol), "monte_carlo_stderr": float(mc_vol_se),
        "exact": float(exact_vol),
        "monte_carlo_abs_err": float(abs(mc_vol - exact_vol)),
    }
    print(f"  ball volume: triple={tri:.4f}, MC={mc_vol:.4f}+/-{mc_vol_se:.4f},"
          f" exact={exact_vol:.6f}")

    # --- 2-D Gaussian over a big box -> pi ---
    gauss, gauss_se = M.monte_carlo_integral(
        lambda x, y: np.exp(-(x ** 2 + y ** 2)), [(-6, 6), (-6, 6)], 2_000_000, 1
    )
    out["gaussian_integral"] = {
        "monte_carlo": float(gauss), "monte_carlo_stderr": float(gauss_se),
        "exact_pi": float(np.pi), "abs_err": float(abs(gauss - np.pi)),
    }
    print(f"  int e^-(x^2+y^2) dA = {gauss:.5f}+/-{gauss_se:.5f} (exact pi={np.pi:.5f})")

    # --- Monte-Carlo error vs N for the disk area ---
    Ns = np.array([10 ** k for k in range(2, 7)])
    errs = []
    for N in Ns:
        est, _ = M.monte_carlo_volume(
            lambda x, y: x ** 2 + y ** 2 <= 1.0, [(-1, 1), (-1, 1)], int(N), 7
        )
        errs.append(abs(est - np.pi))
    errs = np.array(errs)
    out["mc_error_vs_N"] = {"N": Ns.tolist(), "abs_err": errs.tolist()}

    save_json("multiple_integrals.json", out)

    # --- figures ---
    import matplotlib.pyplot as plt

    rng = np.random.default_rng(3)
    pts = rng.uniform(-1, 1, size=(4000, 2))
    inside = (pts[:, 0] ** 2 + pts[:, 1] ** 2) <= 1
    fig, ax = plt.subplots(figsize=(5.4, 5.4))
    ax.scatter(pts[inside, 0], pts[inside, 1], s=4, color="tab:blue", label="inside")
    ax.scatter(pts[~inside, 0], pts[~inside, 1], s=4, color="tab:red", label="outside")
    th = np.linspace(0, 2 * np.pi, 200)
    ax.plot(np.cos(th), np.sin(th), "k-", lw=2)
    ax.set_aspect("equal"); ax.set_title("Monte-Carlo estimate of pi (hit-or-miss)")
    ax.legend(fontsize=8, loc="upper right")
    savefig(fig, "05_monte_carlo_disk.png")

    fig2, ax2 = plt.subplots(figsize=(6.4, 4.6))
    ax2.loglog(Ns, errs, "o-", label="MC abs error")
    ax2.loglog(Ns, 2.0 / np.sqrt(Ns), "k--", alpha=0.5, label="~ 1/sqrt(N)")
    ax2.set_xlabel("samples N"); ax2.set_ylabel("|estimate - pi|")
    ax2.set_title("Monte-Carlo error decays like 1/sqrt(N)")
    ax2.legend(); ax2.grid(True, which="both", alpha=0.3)
    savefig(fig2, "05_monte_carlo_convergence.png")

    print("saved results/multiple_integrals.json + 2 figures")


if __name__ == "__main__":
    main()
