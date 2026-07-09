"""Demo 03 -- Taylor series: convergence & error (MIT 18.01, Unit 5).

Verifies:
  * partial Taylor sums of e^x, sin, ln(1+x), arctan converge to the true value;
  * the actual truncation error stays below the Lagrange remainder bound;
  * radius-of-convergence behaviour: ln(1+x) converges for |x|<1 and the error
    decays geometrically inside, painfully slowly at the x=1 boundary.

Outputs: results/series.json, two figures.
"""

from __future__ import annotations

import numpy as np

from _util import banner, save_json, savefig
from calculus import series as S


def main():
    banner("Demo 03: Taylor series convergence & error (18.01 Unit 5)")
    out = {}

    # --- value checks at high order ---
    value_checks = {
        "exp(1)": (S.exp_coeffs, 1.0, np.e, 25),
        "sin(0.5)": (S.sin_coeffs, 0.5, np.sin(0.5), 15),
        "arctan(0.5)": (S.arctan_coeffs, 0.5, np.arctan(0.5), 25),
        "ln(1.5)": (S.log1p_coeffs, 0.5, np.log(1.5), 60),
    }
    out["value_checks"] = {}
    for name, (fn, x, exact, order) in value_checks.items():
        approx = float(S.taylor_poly_eval(fn(order), 0.0, x))
        out["value_checks"][name] = {
            "order": order, "approx": approx, "exact": float(exact),
            "abs_err": float(abs(approx - exact)),
        }
        print(f"  {name:12s} order {order:2d}: {approx:.12f} (exact {exact:.12f},"
              f" err {abs(approx-exact):.2e})")

    # --- Lagrange remainder bound holds for e^x on [0,1] ---
    # |f^{(n+1)}| = e^x <= e on [0,1]; bound = e * 1^{n+1}/(n+1)!
    lag_rows = []
    for n in range(1, 11):
        approx = float(S.taylor_poly_eval(S.exp_coeffs(n), 0.0, 1.0))
        actual = abs(approx - np.e)
        bound = S.lagrange_remainder_bound(np.e, 1.0, 0.0, n)
        lag_rows.append({"order": n, "actual_err": actual, "lagrange_bound": bound,
                         "bound_holds": bool(actual <= bound + 1e-15)})
    out["lagrange_bound_exp"] = lag_rows
    all_hold = all(r["bound_holds"] for r in lag_rows)
    out["lagrange_bound_always_holds"] = all_hold
    print(f"  Lagrange bound holds for every order 1..10 on e^x[0,1]: {all_hold}")

    # --- convergence curves ---
    orders = np.arange(1, 26)
    err_exp = S.convergence_errors(S.exp_coeffs, np.e, 1.0, orders)
    err_sin = S.convergence_errors(S.sin_coeffs, np.sin(2.0), 2.0, orders)
    err_ln_in = S.convergence_errors(S.log1p_coeffs, np.log(1.5), 0.5, orders)  # x=0.5 inside
    err_ln_bd = S.convergence_errors(S.log1p_coeffs, np.log(2.0), 1.0, orders)  # x=1 boundary
    out["convergence_tail"] = {
        "exp_err_order25": float(err_exp[-1]),
        "sin@2_err_order25": float(err_sin[-1]),
        "ln1.5_err_order25": float(err_ln_in[-1]),
        "ln2_boundary_err_order25": float(err_ln_bd[-1]),
    }
    print(f"  ln(1.5) err @order25 = {err_ln_in[-1]:.2e}  vs"
          f"  ln(2) boundary err = {err_ln_bd[-1]:.2e} (slow!)")

    # --- figures ---
    import matplotlib.pyplot as plt

    # (a) Taylor polynomials of sin at increasing order
    xx = np.linspace(-2 * np.pi, 2 * np.pi, 600)
    fig, ax = plt.subplots(figsize=(6.8, 4.6))
    ax.plot(xx, np.sin(xx), "k-", lw=2.5, label="sin x")
    for order, c in [(3, "tab:blue"), (5, "tab:green"), (7, "tab:orange"),
                     (11, "tab:red")]:
        ax.plot(xx, S.taylor_poly_eval(S.sin_coeffs(order), 0.0, xx),
                "--", color=c, label=f"T_{order}")
    ax.set_ylim(-2.2, 2.2)
    ax.set_title("Taylor polynomials of sin x about 0")
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.legend(fontsize=8, ncol=2)
    ax.grid(True, alpha=0.3)
    savefig(fig, "03_taylor_sin.png")

    # (b) error decay
    fig2, ax2 = plt.subplots(figsize=(6.8, 4.6))
    ax2.semilogy(orders, np.maximum(err_exp, 1e-18), "o-", label="e^x at x=1")
    ax2.semilogy(orders, np.maximum(err_ln_in, 1e-18), "s-", label="ln(1+x) at x=0.5 (inside)")
    ax2.semilogy(orders, np.maximum(err_ln_bd, 1e-18), "^-", label="ln(1+x) at x=1 (boundary)")
    ax2.set_xlabel("Taylor order n"); ax2.set_ylabel("absolute error")
    ax2.set_title("Taylor truncation error vs order")
    ax2.legend(fontsize=8); ax2.grid(True, which="both", alpha=0.3)
    savefig(fig2, "03_taylor_error.png")

    save_json("series.json", out)
    print("saved results/series.json + 2 figures")


if __name__ == "__main__":
    main()
