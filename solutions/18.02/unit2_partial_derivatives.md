# 18.02 Unit 2 — Partial Derivatives (worked solutions)

Tangent-plane approximation, the multivariable chain rule, the gradient and
directional derivatives, the second-derivative test, and Lagrange multipliers.
The gradient / directional-derivative / Hessian operators are implemented in
`calculus/vector_calculus.py` and checked in `demos/demo_04_vector_fields.py`.

---

## P1. Tangent plane and linear approximation

**Find the tangent plane to $z=f(x,y)=x^2+y^2$ at $(1,2)$ and use it to
approximate $f(1.1,1.9)$.**

$f_x=2x,\ f_y=2y$, so at $(1,2)$: $f=5$, $f_x=2$, $f_y=4$. Tangent plane:

$$
z=5+2(x-1)+4(y-2).
$$

Approx $f(1.1,1.9)\approx5+2(0.1)+4(-0.1)=5-0.2=4.8$ (true value $4.82$). The
gradient $\nabla f(1,2)=\langle2,4\rangle$ matches
`vector_calculus.gradient` on the 2-D analogue.

## P2. Multivariable chain rule

**If $w=x^2y$ with $x=\cos t$, $y=\sin t$, find $\dfrac{dw}{dt}$.**

$$
\frac{dw}{dt}=w_x\dot x+w_y\dot y=(2xy)(-\sin t)+(x^2)(\cos t).
$$

Substituting $x=\cos t,\ y=\sin t$:

$$
\frac{dw}{dt}=-2\cos t\sin^2 t+\cos^3 t=\cos t\,(\cos^2t-2\sin^2t).
$$

## P3. Gradient and directional derivative

**For $f(x,y,z)=x^2+y^2+z^2$, find the directional derivative at $(1,2,3)$ in
the direction $\langle1,1,1\rangle$, and the direction of steepest ascent.**

$\nabla f=\langle2x,2y,2z\rangle=\langle2,4,6\rangle$ at $(1,2,3)$. The unit
direction is $\hat u=\tfrac{1}{\sqrt3}\langle1,1,1\rangle$, so

$$
D_{\hat u}f=\nabla f\cdot\hat u=\frac{2+4+6}{\sqrt3}=\frac{12}{\sqrt3}=4\sqrt3\approx6.928.
$$

`directional_derivative(f, [1,2,3], [1,1,1])` returns $6.92820323$
(`results/vector_fields.json`). Steepest ascent is along $\nabla f=\langle2,4,6\rangle$;
the maximal rate is $|\nabla f|=2\sqrt{14}$.

## P4. Second-derivative test for local extrema

**Classify the critical points of $f(x,y)=x^3-3xy+y^3$.**

$f_x=3x^2-3y=0,\ f_y=-3x+3y^2=0\Rightarrow y=x^2$ and $x=y^2=x^4$, so
$x(x^3-1)=0\Rightarrow x=0$ or $x=1$. Critical points $(0,0)$ and $(1,1)$.

Second partials: $f_{xx}=6x,\ f_{yy}=6y,\ f_{xy}=-3$. Discriminant
$D=f_{xx}f_{yy}-f_{xy}^2=36xy-9$.

* At $(0,0)$: $D=-9<0\Rightarrow$ **saddle**.
* At $(1,1)$: $D=36-9=27>0$ and $f_{xx}=6>0\Rightarrow$ **local minimum**.

The Hessian $\begin{pmatrix}6x&-3\\-3&6y\end{pmatrix}$ is exactly what
`vector_calculus.hessian` computes numerically.

## P5. Lagrange multipliers

**Maximize $f(x,y)=xy$ subject to $x^2+y^2=8$.**

$\nabla f=\lambda\nabla g$ with $g=x^2+y^2$: $y=2\lambda x,\ x=2\lambda y$.
Multiplying, $xy=4\lambda^2xy$; assuming $xy\ne0$, $\lambda^2=\tfrac14$,
$\lambda=\pm\tfrac12$. With $\lambda=\tfrac12$, $y=x$; the constraint gives
$2x^2=8\Rightarrow x=\pm2$, so $(2,2)$ and $(-2,-2)$ with $f=4$ (maxima).
$\lambda=-\tfrac12$ gives $y=-x$, points $(2,-2),(-2,2)$ with $f=-4$ (minima).
Maximum value $\boxed{4}$.
