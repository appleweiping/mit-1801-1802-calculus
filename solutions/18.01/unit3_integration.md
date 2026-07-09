# 18.01 Unit 3 — The Definite Integral and its Applications (worked solutions)

Riemann sums and their limit, the Fundamental Theorem of Calculus, areas and
volumes, and numerical integration. The quadrature rules are in
`calculus/integration.py`; convergence orders are measured in
`demos/demo_02_integration.py`.

---

## P1. A definite integral as a limit of Riemann sums

**Evaluate $\displaystyle\int_0^1 x^2\,dx$ as a limit of right-endpoint sums.**

With $n$ equal subintervals, $x_k=k/n$, $\Delta x=1/n$:

$$
S_n=\sum_{k=1}^{n}\left(\frac{k}{n}\right)^2\frac1n
=\frac{1}{n^3}\sum_{k=1}^n k^2
=\frac{1}{n^3}\cdot\frac{n(n+1)(2n+1)}{6}
=\frac{(n+1)(2n+1)}{6n^2}.
$$

As $n\to\infty$ this $\to\dfrac{2}{6}=\dfrac13$. Simpson's rule nails
$\int_0^1x^2\,dx$ to machine precision (`abs_err` $5.6\times10^{-17}$ in
`results/integration.json`) because Simpson is exact for polynomials of degree
$\le3$.

## P2. First Fundamental Theorem

**Compute $\dfrac{d}{dx}\displaystyle\int_{0}^{x^2}\cos(t)\,dt$.**

Let $F(u)=\int_0^u\cos t\,dt$, so the quantity is $F(x^2)$. By FTC-1,
$F'(u)=\cos u$, and by the chain rule

$$
\frac{d}{dx}F(x^2)=F'(x^2)\cdot2x=2x\cos(x^2).
$$

## P3. Area between curves

**Find the area enclosed by $y=x$ and $y=x^2$.**

They meet where $x=x^2\Rightarrow x=0,1$; on $(0,1)$, $x\ge x^2$. So

$$
A=\int_0^1(x-x^2)\,dx=\left[\frac{x^2}{2}-\frac{x^3}{3}\right]_0^1
=\frac12-\frac13=\frac16.
$$

## P4. Volume by the disk method

**The region under $y=\sqrt{x}$, $0\le x\le4$, is revolved about the $x$-axis.
Find the volume.**

Disks of radius $\sqrt x$:

$$
V=\int_0^4\pi(\sqrt x)^2\,dx=\pi\int_0^4 x\,dx=\pi\left[\frac{x^2}{2}\right]_0^4=8\pi.
$$

## P5. Numerical integration and error order

**Estimate $\displaystyle\int_0^1 e^{x}\,dx=e-1$ and compare the trapezoid and
Simpson errors as $n$ grows.**

Measured errors from `demos/demo_02_integration.py` (integrand $e^x$):

| rule | empirical order $p$ (error $\sim n^{-p}$) |
|---|---|
| left Riemann | 0.99 |
| midpoint | 2.00 |
| trapezoid | 2.00 |
| Simpson | 4.00 |

Doubling $n$ cuts the Simpson error by $\approx16$, confirming the theoretical
$O(h^4)$ behaviour. The test `test_convergence_order_simpson` asserts the log-2
error ratios exceed $3.5$.
