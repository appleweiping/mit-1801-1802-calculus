"""Demo 02 -- Riemann / Simpson integration & applications (MIT 18.01, Units 3-4).

Verifies:
  * Simpson (O(h^4)) vs trapezoid/midpoint (O(h^2)) vs left-Riemann (O(h)) on a
    smooth integrand, plus the exact benchmark integrals int_0^pi sin = 2 and
    int_0^1 4/(1+x^2) = pi;
  * arc length of the catenary y = cosh x equals sinh(1);
  * lateral surface area of the cone from y = x equals pi*sqrt(2).

Outputs: results/integration.json, two figures.
"""

from __future__ import annotations

import numpy as np

from _util import banner, save_json, savefig
from calculus import integration as I


def main():
    banner("Demo 02: integration & applications (18.01 Units 3-4)")
    out = {}

    # --- benchmark integrals ---
    benchmarks = {
        "int_0^1 x^2 = 1/3": (lambda x: x ** 2, 0.0, 1.0, 1.0 / 3.0),
        "int_0^pi sin = 2": (np.sin, 0.0, np.pi, 2.0),
        "int_0^1 4/(1+x^2) = pi": (lambda x: 4.0 / (1.0 + x ** 2), 0.0, 1.0, np.pi),
    }
    out["benchmarks"] = {}
    for name, (f, a, b, exact) in benchmarks.items():
        row = {
            "exact": float(exact),
            "simpson_n1000": float(I.simpson(f, a, b, 1000)),
            "trapezoid_n1000": float(I.trapezoid(f, a, b, 1000)),
            "adaptive": float(I.adaptive_simpson(f, a, b, 1e-12)),
        }
        row["simpson_abs_err"] = abs(row["simpson_n1000"] - exact)
        out["benchmarks"][name] = row
        print(f"  {name:24s} simpson={row['simpson_n1000']:.12f}"
              f"  err={row['simpson_abs_err']:.2e}")

    # --- convergence orders on f = e^x over [0,1] (exact = e - 1) ---
    exact = np.e - 1.0
    ns = np.array([4, 8, 16, 32, 64, 128, 256])
    orders = {}
    curves = {}
    for method in ("left", "midpoint", "trapezoid", "simpson"):
        _, errs = I.convergence_table(np.exp, 0.0, 1.0, exact, ns, method)
        errs = np.maximum(errs, 1e-16)
        curves[method] = errs
        slope = np.polyfit(np.log(ns[:5]), np.log(errs[:5]), 1)[0]
        orders[method] = float(-slope)  # error ~ n^{-order}
    out["quadrature_orders"] = orders
    print("Empirical convergence orders (error ~ n^-p):")
    for m, p in orders.items():
        print(f"  {m:9s}: p ~ {p:.2f}")

    # --- geometric applications ---
    arc = I.arc_length(np.sinh, 0.0, 1.0, 4000)  # y = cosh x, y' = sinh x
    cone = I.surface_of_revolution_area(
        lambda x: x, lambda x: np.ones_like(x), 0.0, 1.0, "x", 4000
    )
    out["applications"] = {
        "catenary_arc_length": {"numeric": float(arc), "exact": float(np.sinh(1.0)),
                                 "abs_err": float(abs(arc - np.sinh(1.0)))},
        "cone_surface_area": {"numeric": float(cone), "exact": float(np.pi * np.sqrt(2)),
                               "abs_err": float(abs(cone - np.pi * np.sqrt(2)))},
    }
    print(f"  arc length cosh[0,1]  = {arc:.10f} (exact sinh 1 = {np.sinh(1.0):.10f})")
    print(f"  cone lateral area     = {cone:.10f} (exact pi*sqrt2 = {np.pi*np.sqrt(2):.10f})")

    # --- figures ---
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6.5, 4.6))
    for method, errs in curves.items():
        ax.loglog(ns, errs, "o-", label=f"{method} (p~{orders[method]:.1f})")
    ax.set_xlabel("subintervals n"); ax.set_ylabel("absolute error")
    ax.set_title("Quadrature error vs n  (int_0^1 e^x dx)")
    ax.legend(fontsize=8); ax.grid(True, which="both", alpha=0.3)
    savefig(fig, "02_quadrature_convergence.png")

    # Riemann-sum picture (left rule, coarse) of a smooth curve
    f = lambda x: 0.5 + 0.5 * np.sin(x) + 0.15 * x
    a, b, n = 0.0, 6.0, 12
    xx = np.linspace(a, b, 400)
    xl = np.linspace(a, b, n + 1)
    h = (b - a) / n
    fig2, ax2 = plt.subplots(figsize=(6.5, 4.6))
    ax2.plot(xx, f(xx), "b-", lw=2, label="f(x)")
    ax2.bar(xl[:-1], f(xl[:-1]), width=h, align="edge", alpha=0.3,
            edgecolor="k", color="tab:orange", label=f"left Riemann, n={n}")
    ax2.set_title("Riemann sum approximating the area under a curve")
    ax2.set_xlabel("x"); ax2.set_ylabel("f(x)"); ax2.legend()
    savefig(fig2, "02_riemann_sum.png")

    save_json("integration.json", out)
    print("saved results/integration.json + 2 figures")


if __name__ == "__main__":
    main()
