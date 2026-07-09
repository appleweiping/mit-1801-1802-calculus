# 18.02 Unit 3 — Double Integrals and Line Integrals in the Plane (worked solutions)

Double integrals (Cartesian and polar), vector fields, work/line integrals, and
Green's theorem. Verified in `calculus/multiple_integrals.py`,
`calculus/line_surface.py`, `demos/demo_05_*` and `demos/demo_06_*`.

---

## P1. Double integral by iteration

**Evaluate $\displaystyle\iint_R xy\,dA$ over the triangle
$R=\{0\le x\le1,\ 0\le y\le x\}$.**

$$
\iint_R xy\,dA=\int_0^1\!\!\int_0^x xy\,dy\,dx
=\int_0^1 x\cdot\frac{x^2}{2}\,dx=\int_0^1\frac{x^3}{2}\,dx=\frac18.
$$

`double_integral_region(x*y, 0,1, 0, x)` returns $0.125$ to $10^{-9}$
(`test_double_integral_region_triangle`).

## P2. Switching to polar coordinates

**Compute $\displaystyle\iint_D e^{-(x^2+y^2)}\,dA$ over the disk $x^2+y^2\le R^2$,
and let $R\to\infty$.**

With $x=r\cos\theta,\ y=r\sin\theta,\ dA=r\,dr\,d\theta$:

$$
\iint_D e^{-(x^2+y^2)}dA=\int_0^{2\pi}\!\!\int_0^R e^{-r^2}r\,dr\,d\theta
=2\pi\left[-\tfrac12e^{-r^2}\right]_0^R=\pi\left(1-e^{-R^2}\right).
$$

As $R\to\infty$ this $\to\pi$ — the 2-D Gaussian integral. The Monte-Carlo
estimate in `demo_05` gives $3.147\pm0.010$, consistent with $\pi$.

## P3. Area of the unit disk, three ways

The Cartesian Type-I integral $\int_{-1}^{1}\int_{-\sqrt{1-x^2}}^{\sqrt{1-x^2}}dy\,dx$
has vertical tangents at $x=\pm1$ (the integrand $2\sqrt{1-x^2}$ has infinite
slope), so Simpson converges only slowly: measured error $5.7\times10^{-5}$ at
$n=800$. Monte-Carlo hit-or-miss gives $3.1416\pm0.0016$. Both agree with the
exact $\pi$ (`results/multiple_integrals.json`). Lesson: match the coordinate
system / method to the geometry.

## P4. Work integral of a vector field

**Find the work $\displaystyle\oint_C \mathbf F\cdot d\mathbf r$ for
$\mathbf F=\langle -y,x\rangle$ around the unit circle, counterclockwise.**

Parametrize $\mathbf r(t)=\langle\cos t,\sin t\rangle$,
$\mathbf r'(t)=\langle-\sin t,\cos t\rangle$,
$\mathbf F(\mathbf r(t))=\langle-\sin t,\cos t\rangle$. Then

$$
\oint_C\mathbf F\cdot d\mathbf r=\int_0^{2\pi}(\sin^2t+\cos^2t)\,dt=\int_0^{2\pi}1\,dt=2\pi.
$$

`line_integral_vector` returns $6.28318531$ (`test_work_rotation_field_around_circle`).

## P5. Green's theorem

**Verify Green's theorem for $\mathbf F=\langle -y,x\rangle$ on the unit disk.**

Green: $\displaystyle\oint_C(P\,dx+Q\,dy)=\iint_R(Q_x-P_y)\,dA$. Here $P=-y$,
$Q=x$, so $Q_x-P_y=1-(-1)=2$ and

$$
\iint_R 2\,dA=2\cdot(\text{area of disk})=2\pi,
$$

matching the line integral from P4. Numerically the two sides are
$6.283185$ (line) and $6.28227$ (area, slightly under due to the sqrt-boundary
of the disk), differing by $9\times10^{-4}$ (`green_theorem_check`,
`results/line_surface.json`). A conservative field such as
$\mathbf F=\nabla(x^2y)=\langle2xy,x^2\rangle$ instead gives $Q_x-P_y=0$ and
zero net work (verified to $10^{-6}$ in `test_conservative_field_zero_net_work`).
