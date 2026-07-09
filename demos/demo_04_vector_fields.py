"""Demo 04 -- Gradient, divergence, curl & field visualizations (MIT 18.02, U2/U3/U4).

Verifies:
  * gradient / directional derivative of f = x^2 + y^2 + z^2;
  * divergence and curl of the radial field (x,y,z), the rotation field (-y,x,0)
    and a conservative field grad(xyz), against their closed forms;
  * that grad(xyz) is detected as conservative (curl = 0) while (-y,x,0) is not.

Figures: a slope field for the ODE y' = x - y with a numerical solution curve;
level sets of a scalar field with its (perpendicular) gradient field.

Outputs: results/vector_fields.json, two figures.
"""

from __future__ import annotations

import numpy as np

from _util import banner, save_json, savefig
from calculus import vector_calculus as V


def main():
    banner("Demo 04: gradient / divergence / curl (18.02 Units 2-4)")
    out = {}

    # --- gradient & directional derivative ---
    f = lambda p: p[0] ** 2 + p[1] ** 2 + p[2] ** 2
    g = V.gradient(f, [1.0, 2.0, 3.0])
    Du = V.directional_derivative(f, [1.0, 2.0, 3.0], [1.0, 1.0, 1.0])
    lap = V.laplacian(f, [1.0, 2.0, 3.0])
    out["scalar_field_x2y2z2"] = {
        "gradient": g.tolist(), "gradient_exact": [2.0, 4.0, 6.0],
        "grad_abs_err": float(np.linalg.norm(g - np.array([2, 4, 6]))),
        "dir_deriv_(1,1,1)": float(Du),
        "dir_deriv_exact": float((2 + 4 + 6) / np.sqrt(3)),
        "laplacian": float(lap), "laplacian_exact": 6.0,
    }
    print(f"  grad(x^2+y^2+z^2)@(1,2,3) = {g}  (exact [2,4,6])")
    print(f"  D_(1,1,1) f = {Du:.8f}  (exact {(12)/np.sqrt(3):.8f})")
    print(f"  laplacian = {lap:.8f} (exact 6)")

    # --- divergence & curl of the three canonical fields ---
    fields = {
        "radial (x,y,z)": (lambda p: np.array([p[0], p[1], p[2]]), 3.0, [0, 0, 0]),
        "rotation (-y,x,0)": (lambda p: np.array([-p[1], p[0], 0.0]), 0.0, [0, 0, 2]),
        "conservative grad(xyz)": (
            lambda p: np.array([p[1] * p[2], p[0] * p[2], p[0] * p[1]]), None, [0, 0, 0]),
    }
    p0 = np.array([1.3, -0.7, 2.1])
    out["fields"] = {}
    for name, (F, div_exact, curl_exact) in fields.items():
        dv = V.divergence(F, p0)
        cl = V.curl(F, p0)
        cons = V.is_conservative(F, p0)
        row = {"divergence": float(dv), "curl": cl.tolist(),
               "curl_exact": list(map(float, curl_exact)),
               "curl_abs_err": float(np.linalg.norm(cl - np.array(curl_exact, float))),
               "is_conservative": cons}
        if div_exact is not None:
            row["divergence_exact"] = float(div_exact)
            row["div_abs_err"] = float(abs(dv - div_exact))
        out["fields"][name] = row
        print(f"  {name:24s} div={dv:+.6f} curl={cl}  conservative={cons}")

    save_json("vector_fields.json", out)

    # --- figure 1: slope field of dy/dx = x - y + solution ---
    import matplotlib.pyplot as plt

    slope = lambda x, y: x - y
    xs = np.linspace(-3, 3, 22)
    ys = np.linspace(-3, 3, 22)
    X, Y = np.meshgrid(xs, ys)
    Sx = np.ones_like(X)
    Sy = slope(X, Y)
    norm = np.hypot(Sx, Sy)
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    ax.quiver(X, Y, Sx / norm, Sy / norm, angles="xy", pivot="mid",
              scale=32, width=0.0025, color="0.5")
    # integrate one solution with RK4 from (-3, 2)
    x, y = -3.0, 2.0
    h = 0.02
    xs_sol, ys_sol = [x], [y]
    while x < 3.0:
        k1 = slope(x, y)
        k2 = slope(x + h / 2, y + h / 2 * k1)
        k3 = slope(x + h / 2, y + h / 2 * k2)
        k4 = slope(x + h, y + h * k3)
        y += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        x += h
        xs_sol.append(x); ys_sol.append(y)
    ax.plot(xs_sol, ys_sol, "r-", lw=2.2, label="solution through (-3, 2)")
    ax.plot(xs, xs - 1, "b--", lw=1.5, alpha=0.7, label="asymptote y = x - 1")
    ax.set_xlim(-3, 3); ax.set_ylim(-3, 3)
    ax.set_title("Slope field of  dy/dx = x - y")
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.legend(fontsize=8)
    savefig(fig, "04_slope_field.png")

    # --- figure 2: level sets + gradient field of f = x^2 + 2 y^2 ---
    fs = lambda x, y: x ** 2 + 2 * y ** 2
    xs = np.linspace(-2.2, 2.2, 400)
    ys = np.linspace(-1.7, 1.7, 400)
    X, Y = np.meshgrid(xs, ys)
    Z = fs(X, Y)
    xg = np.linspace(-2.0, 2.0, 15)
    yg = np.linspace(-1.5, 1.5, 15)
    XG, YG = np.meshgrid(xg, yg)
    GX, GY = 2 * XG, 4 * YG  # analytic gradient of x^2 + 2y^2
    fig2, ax2 = plt.subplots(figsize=(6.8, 5.0))
    cs = ax2.contour(X, Y, Z, levels=[0.5, 1, 2, 4, 6, 9], cmap="viridis")
    ax2.clabel(cs, inline=True, fontsize=7)
    gn = np.hypot(GX, GY); gn[gn == 0] = 1
    ax2.quiver(XG, YG, GX / gn, GY / gn, color="crimson", scale=28, width=0.003,
               alpha=0.8)
    ax2.set_title("Level sets of f = x^2 + 2y^2 with gradient field (perpendicular)")
    ax2.set_xlabel("x"); ax2.set_ylabel("y"); ax2.set_aspect("equal")
    savefig(fig2, "04_level_sets_gradient.png")

    print("saved results/vector_fields.json + 2 figures")


if __name__ == "__main__":
    main()
