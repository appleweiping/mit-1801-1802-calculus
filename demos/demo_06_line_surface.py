"""Demo 06 -- Line/surface integrals & the integral theorems (MIT 18.02, U3/U4).

Verifies numerically:
  * work of the rotation field (-y, x) around the unit circle = 2*pi;
  * a conservative field does zero net work around a closed loop;
  * Green's theorem: circulation = double integral of the scalar curl;
  * surface area & outward flux of (x,y,z) through the unit sphere = 4*pi
    (divergence theorem: div = 3, volume 4pi/3);
  * divergence theorem on a box;
  * Stokes' theorem on a disk.

Figure: the rotation field with the oriented boundary circle; a 3-D sphere
surface with a sampled outward-flux field.

Outputs: results/line_surface.json, two figures.
"""

from __future__ import annotations

import numpy as np

from _util import banner, save_json, savefig
from calculus import line_surface as L


def main():
    banner("Demo 06: line/surface integrals & theorems (18.02 Units 3-4)")
    out = {}
    twopi = 2.0 * np.pi

    # --- work integrals ---
    Frot = lambda p: np.array([-p[1], p[0]])
    circle = lambda t: np.array([np.cos(t), np.sin(t)])
    work_rot = L.line_integral_vector(Frot, circle, 0.0, twopi)

    # conservative field F = grad(x^2 y) = (2xy, x^2); net work around loop = 0
    Fcons = lambda p: np.array([2 * p[0] * p[1], p[0] ** 2])
    ellipse = lambda t: np.array([2 * np.cos(t), np.sin(t)])
    work_cons = L.line_integral_vector(Fcons, ellipse, 0.0, twopi)

    # arc length of unit circle via scalar line integral = 2pi
    arclen = L.line_integral_scalar(lambda p: 1.0, circle, 0.0, twopi)
    out["line_integrals"] = {
        "work_rotation_around_circle": float(work_rot), "exact": float(twopi),
        "abs_err": float(abs(work_rot - twopi)),
        "work_conservative_closed_loop": float(work_cons), "exact_zero": 0.0,
        "unit_circle_arclength": float(arclen),
    }
    print(f"  work (-y,x) around circle = {work_rot:.8f} (exact 2pi={twopi:.8f})")
    print(f"  work conservative loop    = {work_cons:.2e} (exact 0)")
    print(f"  unit-circle arc length    = {arclen:.8f} (exact 2pi)")

    # --- Green's theorem on the unit disk, P=-y, Q=x  (curl = 2, area pi) ---
    circ, area = L.green_theorem_check(
        lambda x, y: -y, lambda x, y: x, circle, 0.0, twopi,
        -1.0, 1.0,
        lambda x: -np.sqrt(np.clip(1 - x ** 2, 0, None)),
        lambda x: np.sqrt(np.clip(1 - x ** 2, 0, None)),
    )
    out["green_theorem"] = {
        "circulation": float(circ), "double_integral_curl": float(area),
        "exact": float(twopi), "sides_abs_diff": float(abs(circ - area)),
    }
    print(f"  Green: circulation={circ:.6f}  area-integral={area:.6f}"
          f" (exact 2pi={twopi:.6f})")

    # --- unit sphere: area & flux of (x,y,z) ---
    sphere = lambda u, v: np.array(
        [np.sin(u) * np.cos(v), np.sin(u) * np.sin(v), np.cos(u)]
    )
    Frad = lambda p: np.array([p[0], p[1], p[2]])
    area_sphere = L.surface_area(sphere, 0.0, np.pi, 0.0, twopi, 160, 160)
    flux_sphere = L.flux_integral(Frad, sphere, 0.0, np.pi, 0.0, twopi, 160, 160)
    out["unit_sphere"] = {
        "surface_area": float(area_sphere), "area_exact": float(4 * np.pi),
        "area_abs_err": float(abs(area_sphere - 4 * np.pi)),
        "outward_flux_radial": float(flux_sphere), "flux_exact": float(4 * np.pi),
        "flux_abs_err": float(abs(flux_sphere - 4 * np.pi)),
    }
    print(f"  sphere area = {area_sphere:.6f} (exact 4pi={4*np.pi:.6f})")
    print(f"  flux (x,y,z) through sphere = {flux_sphere:.6f} (exact 4pi)")

    # --- divergence theorem on the box [0,1]x[0,2]x[0,3] with F=(x,y,z) ---
    flux_box, div_box = L.divergence_theorem_check_box(Frad, 0, 1, 0, 2, 0, 3)
    out["divergence_theorem_box"] = {
        "surface_flux": float(flux_box), "volume_div_integral": float(div_box),
        "exact": float(3 * (1 * 2 * 3)), "sides_abs_diff": float(abs(flux_box - div_box)),
    }
    print(f"  Divergence thm box: flux={flux_box:.6f} volume-int={div_box:.6f}"
          f" (exact {3*6})")

    # --- Stokes on a disk with F = (-y, x, 0): curl=(0,0,2), area pi -> 2pi ---
    s_circ, s_flux = L.stokes_theorem_check_disk(
        lambda p: np.array([-p[1], p[0], 0.0]), 1.0
    )
    out["stokes_theorem_disk"] = {
        "boundary_circulation": float(s_circ), "curl_flux": float(s_flux),
        "exact": float(twopi), "sides_abs_diff": float(abs(s_circ - s_flux)),
    }
    print(f"  Stokes disk: circulation={s_circ:.6f} curl-flux={s_flux:.6f}"
          f" (exact 2pi)")

    save_json("line_surface.json", out)

    # --- figure 1: rotation field + oriented circle ---
    import matplotlib.pyplot as plt

    xs = np.linspace(-1.6, 1.6, 17)
    X, Y = np.meshgrid(xs, xs)
    U, Vv = -Y, X
    n = np.hypot(U, Vv); n[n == 0] = 1
    fig, ax = plt.subplots(figsize=(5.8, 5.8))
    ax.quiver(X, Y, U / n, Vv / n, color="0.55", scale=26, width=0.003)
    th = np.linspace(0, twopi, 200)
    ax.plot(np.cos(th), np.sin(th), "b-", lw=2.5)
    # arrows to indicate orientation
    for t in np.linspace(0, twopi, 8, endpoint=False):
        ax.annotate("", xy=(np.cos(t + 0.12), np.sin(t + 0.12)),
                    xytext=(np.cos(t), np.sin(t)),
                    arrowprops=dict(arrowstyle="->", color="b", lw=2))
    ax.set_aspect("equal"); ax.set_xlim(-1.7, 1.7); ax.set_ylim(-1.7, 1.7)
    ax.set_title("Rotation field F=(-y,x): work = 2*pi around the unit circle")
    ax.set_xlabel("x"); ax.set_ylabel("y")
    savefig(fig, "06_rotation_field.png")

    # --- figure 2: 3-D sphere surface with outward normals ---
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
    u = np.linspace(0, np.pi, 40)
    v = np.linspace(0, twopi, 60)
    U2, V2 = np.meshgrid(u, v)
    Xs = np.sin(U2) * np.cos(V2)
    Ys = np.sin(U2) * np.sin(V2)
    Zs = np.cos(U2)
    fig2 = plt.figure(figsize=(6.2, 5.6))
    ax3 = fig2.add_subplot(111, projection="3d")
    ax3.plot_surface(Xs, Ys, Zs, cmap="coolwarm", alpha=0.7,
                     linewidth=0, antialiased=True, rstride=2, cstride=2)
    uu = np.linspace(0.3, np.pi - 0.3, 6)
    vv = np.linspace(0, twopi, 10, endpoint=False)
    for ui in uu:
        for vi in vv:
            x0 = np.sin(ui) * np.cos(vi); y0 = np.sin(ui) * np.sin(vi); z0 = np.cos(ui)
            ax3.quiver(x0, y0, z0, x0, y0, z0, length=0.3, color="k", alpha=0.5,
                       linewidth=0.6)
    ax3.set_title("Unit sphere: outward normal = radial field (flux = 4*pi)")
    ax3.set_box_aspect((1, 1, 1))
    savefig(fig2, "06_sphere_surface.png")

    print("saved results/line_surface.json + 2 figures")


if __name__ == "__main__":
    main()
