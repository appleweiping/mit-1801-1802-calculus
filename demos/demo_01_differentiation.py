"""Demo 01 -- Numerical differentiation & Newton's method (MIT 18.01, Units 1-2).

Verifies:
  * central difference is O(h^2), forward is O(h), Richardson is O(h^4);
  * Newton's method converges quadratically to sqrt(2) and to the fixed point
    of cos (Dottie number), matching bisection/secant.

Outputs: results/differentiation.json, two figures.
"""

from __future__ import annotations

import numpy as np

from _util import banner, save_json, savefig
from calculus import differentiation as D
from calculus import roots


def main():
    banner("Demo 01: differentiation & Newton (18.01 Units 1-2)")
    out = {}

    # --- convergence order of the difference formulas on f = sin at x = 1 ---
    x0, exact = 1.0, np.cos(1.0)
    hs = np.logspace(-1, -5, 9)
    order_fits = {}
    err_curves = {}
    for method in ("forward", "central", "richardson"):
        _, errs = D.derivative_convergence(np.sin, x0, exact, hs, method)
        err_curves[method] = errs
        # fit slope in log-log over the well-behaved (larger h) region
        mask = hs >= 1e-3
        slope = np.polyfit(np.log(hs[mask]), np.log(errs[mask]), 1)[0]
        order_fits[method] = float(slope)
    out["derivative_error_orders"] = order_fits
    print("Empirical error orders (log-log slope):")
    for m, s in order_fits.items():
        print(f"  {m:11s}: ~ h^{s:.2f}")

    # cross-check a few exact derivatives
    checks = {
        "d/dx sin @1 (central)": (D.central_difference(np.sin, 1.0), np.cos(1.0)),
        "d/dx sin @1 (richardson)": (D.richardson_derivative(np.sin, 1.0), np.cos(1.0)),
        "d2/dx2 x^3 @2": (D.second_derivative(lambda x: x ** 3, 2.0), 12.0),
        "d3/dx3 x^3 (nth)": (D.nth_derivative(lambda x: x ** 3, 0.0, 3, h=1e-2), 6.0),
    }
    out["point_checks"] = {
        k: {"numeric": float(v), "exact": float(e), "abs_err": float(abs(v - e))}
        for k, (v, e) in checks.items()
    }
    for k, (v, e) in checks.items():
        print(f"  {k:26s} = {v:.10f}  (exact {e:.6f})")

    # --- Newton's method: sqrt(2) and cos(x) = x ---
    r_sqrt = roots.newton(lambda x: x * x - 2.0, 1.0)
    r_dottie = roots.newton(lambda x: np.cos(x) - x, 0.5)
    r_bis = roots.bisection(lambda x: x * x - 2.0, 0.0, 2.0)
    r_sec = roots.secant(lambda x: x * x - 2.0, 0.0, 2.0)
    out["newton"] = {
        "sqrt2": {
            "root": r_sqrt.root, "iters": r_sqrt.iterations,
            "abs_err": float(abs(r_sqrt.root - np.sqrt(2))),
        },
        "dottie_cos_fixed_point": {
            "root": r_dottie.root, "iters": r_dottie.iterations,
            "residual": r_dottie.residual,
        },
        "bisection_sqrt2_iters": r_bis.iterations,
        "secant_sqrt2_iters": r_sec.iterations,
    }
    print(f"  Newton sqrt(2) = {r_sqrt.root:.15f} in {r_sqrt.iterations} iters"
          f" (bisection took {r_bis.iterations})")
    print(f"  Newton cos(x)=x -> {r_dottie.root:.15f} in {r_dottie.iterations} iters")

    # --- figures ---
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6.5, 4.6))
    for method, errs in err_curves.items():
        ax.loglog(hs, errs, "o-", label=f"{method} (~h^{order_fits[method]:.2f})")
    ax.loglog(hs, hs, "k--", alpha=0.4, label="slope 1 ref")
    ax.loglog(hs, hs ** 2, "k:", alpha=0.4, label="slope 2 ref")
    ax.set_xlabel("step size h"); ax.set_ylabel("absolute error")
    ax.set_title("Finite-difference error vs h  (d/dx sin at x=1)")
    ax.legend(fontsize=8); ax.grid(True, which="both", alpha=0.3)
    savefig(fig, "01_fd_convergence.png")

    # Newton quadratic convergence: error of iterates
    errs_newton = np.abs(np.array(r_sqrt.history) - np.sqrt(2)) + 1e-18
    fig2, ax2 = plt.subplots(figsize=(6.5, 4.6))
    ax2.semilogy(range(len(errs_newton)), errs_newton, "o-", label="Newton")
    errs_bis = np.abs(np.array(r_bis.history) - np.sqrt(2)) + 1e-18
    ax2.semilogy(range(len(errs_bis)), errs_bis, "s--", label="Bisection")
    ax2.set_xlabel("iteration"); ax2.set_ylabel("|x_n - sqrt(2)|")
    ax2.set_title("Newton (quadratic) vs bisection (linear) convergence")
    ax2.legend(); ax2.grid(True, which="both", alpha=0.3)
    savefig(fig2, "01_newton_convergence.png")

    save_json("differentiation.json", out)
    print("saved results/differentiation.json + 2 figures")


if __name__ == "__main__":
    main()
