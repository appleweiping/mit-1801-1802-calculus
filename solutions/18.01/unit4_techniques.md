# 18.01 Unit 4 — Techniques of Integration (worked solutions)

Trigonometric substitution, partial fractions, integration by parts, arc length,
and polar coordinates. Arc length and surface area are verified numerically in
`calculus/integration.py` (`arc_length`, `surface_of_revolution_area`).

---

## P1. Integration by parts

**Evaluate $\displaystyle\int x\,e^{x}\,dx$ and $\displaystyle\int \ln x\,dx$.**

For $\int x e^x\,dx$ take $u=x,\ dv=e^x dx\Rightarrow du=dx,\ v=e^x$:

$$
\int x e^x\,dx = xe^x-\int e^x\,dx = xe^x-e^x+C=(x-1)e^x+C.
$$

For $\int\ln x\,dx$ take $u=\ln x,\ dv=dx\Rightarrow du=\tfrac1x dx,\ v=x$:

$$
\int\ln x\,dx=x\ln x-\int x\cdot\frac1x\,dx=x\ln x-x+C.
$$

## P2. Trigonometric substitution

**Evaluate $\displaystyle\int\frac{dx}{\sqrt{a^2-x^2}}$, $a>0$.**

Let $x=a\sin\theta$, $dx=a\cos\theta\,d\theta$, $\sqrt{a^2-x^2}=a\cos\theta$ (for
$\theta\in(-\tfrac\pi2,\tfrac\pi2)$):

$$
\int\frac{a\cos\theta\,d\theta}{a\cos\theta}=\int d\theta=\theta+C=\arcsin\!\frac{x}{a}+C.
$$

This is the antiderivative behind the semicircle-area computation used to test
the region integrator in `demos/demo_05_multiple_integrals.py`.

## P3. Partial fractions

**Evaluate $\displaystyle\int\frac{3x+1}{x^2+x-2}\,dx$.**

Factor $x^2+x-2=(x+2)(x-1)$ and write
$\dfrac{3x+1}{(x+2)(x-1)}=\dfrac{A}{x+2}+\dfrac{B}{x-1}$. Clearing denominators,
$3x+1=A(x-1)+B(x+2)$. Set $x=1$: $4=3B\Rightarrow B=\tfrac43$. Set $x=-2$:
$-5=-3A\Rightarrow A=\tfrac53$. Hence

$$
\int\frac{3x+1}{x^2+x-2}\,dx=\frac53\ln|x+2|+\frac43\ln|x-1|+C.
$$

## P4. Arc length

**Find the arc length of the catenary $y=\cosh x$ on $[0,1]$.**

The arc-length integrand is $\sqrt{1+(y')^2}$ with $y'=\sinh x$, and
$1+\sinh^2x=\cosh^2x$, so

$$
L=\int_0^1\sqrt{1+\sinh^2x}\,dx=\int_0^1\cosh x\,dx=\sinh(1)=1.175201\ldots
$$

`integration.arc_length(np.sinh, 0, 1)` returns $1.1752011936$, matching to
$10^{-9}$ (`test_arc_length_catenary`).

## P5. Polar coordinates — area of a cardioid

**Find the area enclosed by $r=1+\cos\theta$.**

Polar area $A=\tfrac12\int_0^{2\pi}r^2\,d\theta$:

$$
A=\frac12\int_0^{2\pi}(1+\cos\theta)^2\,d\theta
=\frac12\int_0^{2\pi}\left(1+2\cos\theta+\cos^2\theta\right)d\theta.
$$

Using $\int_0^{2\pi}\cos\theta\,d\theta=0$ and $\int_0^{2\pi}\cos^2\theta\,d\theta=\pi$:

$$
A=\frac12\left(2\pi+0+\pi\right)=\frac{3\pi}{2}.
$$
