# 18.01 Unit 5 — Exploring the Infinite (worked solutions)

L'Hôpital's rule, improper integrals, and Taylor series with remainder bounds.
The Taylor machinery and Lagrange-bound verification are in
`calculus/series.py` / `demos/demo_03_series.py`.

---

## P1. L'Hôpital's rule

**Evaluate $\displaystyle\lim_{x\to0}\frac{1-\cos x}{x^2}$.**

Both numerator and denominator $\to0$, so apply L'Hôpital twice:

$$
\lim_{x\to0}\frac{1-\cos x}{x^2}
\stackrel{0/0}{=}\lim_{x\to0}\frac{\sin x}{2x}
\stackrel{0/0}{=}\lim_{x\to0}\frac{\cos x}{2}=\frac12.
$$

Equivalently, from the Taylor series $\cos x=1-\tfrac{x^2}{2}+\tfrac{x^4}{24}-\cdots$,
$1-\cos x=\tfrac{x^2}{2}-\cdots$, so the ratio $\to\tfrac12$.

## P2. Improper integral (convergence)

**For which $p$ does $\displaystyle\int_1^\infty\frac{dx}{x^p}$ converge, and what
is the value when it does?**

For $p\ne1$, $\int_1^R x^{-p}\,dx=\dfrac{R^{1-p}-1}{1-p}$. As $R\to\infty$ this
converges iff $1-p<0$, i.e. $p>1$, to the value $\dfrac{1}{p-1}$. For $p=1$,
$\int_1^R x^{-1}dx=\ln R\to\infty$ (diverges). Summary:

$$
\int_1^\infty x^{-p}\,dx=\frac{1}{p-1}\quad(p>1),\qquad\text{diverges for }p\le1.
$$

## P3. Improper integral (value)

**Evaluate $\displaystyle\int_0^\infty e^{-x}\,dx$.**

$\int_0^R e^{-x}\,dx=[-e^{-x}]_0^R=1-e^{-R}\to1$ as $R\to\infty$. So the integral
equals $1$. (This is the normalization constant of the exponential distribution.)

## P4. Taylor series and the Lagrange remainder

**Write the degree-$n$ Taylor polynomial of $e^x$ at $0$ and bound the error on
$[0,1]$.**

$$
e^x=\sum_{k=0}^{n}\frac{x^k}{k!}+R_n(x),\qquad
R_n(x)=\frac{e^{c}}{(n+1)!}x^{n+1}\ \ (0<c<x).
$$

On $[0,1]$, $e^c\le e$ and $x\le1$, so $|R_n(1)|\le\dfrac{e}{(n+1)!}$. Measured
against the true error (`demos/demo_03_series.py`, `results/series.json`):

| $n$ | true $|R_n(1)|$ | Lagrange bound $e/(n+1)!$ |
|---|---|---|
| 3 | $9.9\times10^{-3}$ | $1.1\times10^{-1}$ |
| 5 | $1.6\times10^{-4}$ | $3.8\times10^{-3}$ |
| 8 | $3.0\times10^{-7}$ | $7.5\times10^{-6}$ |

The bound holds at **every** order $1\le n\le10$ (asserted by
`test_lagrange_remainder_bounds_actual_error`).

## P5. Radius of convergence in action

**Compare the convergence of the $\ln(1+x)$ series at $x=\tfrac12$ (inside the
radius) and $x=1$ (on the boundary).**

$\ln(1+x)=\sum_{k\ge1}\dfrac{(-1)^{k+1}}{k}x^k$ has radius of convergence $1$.
At $x=\tfrac12$ the terms shrink geometrically ($|x|^k$), so a degree-25
polynomial is already accurate to $3.9\times10^{-10}$. At the boundary $x=1$ the
series is the alternating harmonic series, converging like $1/n$; the degree-25
error is still $2.0\times10^{-2}$ — five million times worse. Numbers from
`results/series.json` (`convergence_tail`). This is the practical meaning of the
radius of convergence.
