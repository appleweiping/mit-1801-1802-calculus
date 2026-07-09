# 18.02 Unit 4 — Triple Integrals and Surface Integrals in 3-Space (worked solutions)

Triple integrals in cylindrical/spherical coordinates, flux, the divergence
theorem, and Stokes' theorem. All three integral theorems are verified
numerically in `calculus/line_surface.py` and `demos/demo_06_line_surface.py`.

---

## P1. Triple integral in spherical coordinates — volume of a ball

**Find the volume of the ball $x^2+y^2+z^2\le a^2$.**

In spherical coordinates $dV=\rho^2\sin\phi\,d\rho\,d\phi\,d\theta$:

$$
V=\int_0^{2\pi}\!\!\int_0^{\pi}\!\!\int_0^{a}\rho^2\sin\phi\,d\rho\,d\phi\,d\theta
=2\pi\cdot\big[-\cos\phi\big]_0^{\pi}\cdot\frac{a^3}{3}
=2\pi\cdot2\cdot\frac{a^3}{3}=\frac{4}{3}\pi a^3.
$$

For $a=1$: $\tfrac43\pi\approx4.18879$. The tensor-Simpson indicator integral and
Monte-Carlo both reproduce this (`demo_05`: triple $=4.187$, MC $=4.193\pm0.003$).

## P2. Triple integral in cylindrical coordinates

**Find $\displaystyle\iiint_E z\,dV$ where $E$ is the cylinder $x^2+y^2\le1$,
$0\le z\le2$.**

With $dV=r\,dz\,dr\,d\theta$:

$$
\int_0^{2\pi}\!\!\int_0^1\!\!\int_0^2 z\,r\,dz\,dr\,d\theta
=2\pi\int_0^1 r\left[\frac{z^2}{2}\right]_0^2 dr
=2\pi\int_0^1 2r\,dr=2\pi\cdot1=2\pi.
$$

## P3. Flux through a closed surface

**Find the outward flux of $\mathbf F=\langle x,y,z\rangle$ through the unit
sphere directly.**

On the unit sphere the outward unit normal is $\mathbf n=\langle x,y,z\rangle$,
so $\mathbf F\cdot\mathbf n=x^2+y^2+z^2=1$. Thus

$$
\iint_S\mathbf F\cdot\mathbf n\,dS=\iint_S 1\,dS=\text{area}=4\pi.
$$

`flux_integral` over the parametrized sphere returns $12.566371=4\pi$ to
$10^{-3}$ (`test_flux_radial_field_through_sphere`).

## P4. The Divergence Theorem

**Verify the divergence theorem for $\mathbf F=\langle x,y,z\rangle$ on the box
$[0,1]\times[0,2]\times[0,3]$.**

$\operatorname{div}\mathbf F=1+1+1=3$, so the volume side is
$\iiint_V 3\,dV=3\cdot(1\cdot2\cdot3)=18$. The surface side sums the flux over the
six faces. `divergence_theorem_check_box` returns

$$
\text{surface flux}=18.000000,\qquad \iiint_V\operatorname{div}\mathbf F\,dV=18.000000,
$$

agreeing to $<10^{-6}$ (`test_divergence_theorem_box`). A nonlinear field
$\mathbf F=\langle x^2,y^2,z^2\rangle$ (div $=2(x+y+z)$) over $[0,1]^3$ gives
both sides $=3$ (`test_divergence_theorem_nonlinear_field`).

## P5. Stokes' Theorem

**Verify Stokes' theorem for $\mathbf F=\langle -y,x,0\rangle$ over the unit disk
in the plane $z=0$.**

$\operatorname{curl}\mathbf F=\langle0,0,2\rangle$. With upward normal
$\mathbf n=\langle0,0,1\rangle$, the surface side is
$\iint_S(\operatorname{curl}\mathbf F)\cdot\mathbf n\,dS=\iint_S 2\,dA=2\pi$. The
boundary side is the circulation of $\mathbf F$ around the unit circle, $2\pi$
(Unit 3, P4). `stokes_theorem_check_disk` returns

$$
\text{boundary circulation}=6.283185,\qquad\text{curl flux}=6.283185,
$$

matching to $<10^{-4}$ (`test_stokes_theorem_disk`). Stokes with a flat disk and
$\operatorname{curl}\mathbf F=$ const reduces to Green's theorem — the two are
the same statement, one dimension apart.
