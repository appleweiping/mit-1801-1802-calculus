# 18.01 Unit 2 — Applications of Differentiation (worked solutions)

Linear approximation, optimization, related rates, Newton's method and the Mean
Value Theorem. Newton's method is implemented and its quadratic convergence
measured in `calculus/roots.py` / `demos/demo_01_differentiation.py`.

---

## P1. Linear approximation

**Approximate $\sqrt{4.1}$ using the tangent line to $f(x)=\sqrt{x}$ at $x=4$.**

$f(4)=2$, $f'(x)=\tfrac{1}{2\sqrt x}$, $f'(4)=\tfrac14$. The linearization is
$L(x)=2+\tfrac14(x-4)$, so

$$
\sqrt{4.1}\approx L(4.1)=2+\tfrac14(0.1)=2.025.
$$

The true value is $2.024845\ldots$; the error $1.5\times10^{-4}$ is $O((\Delta x)^2)$,
exactly the second-order Taylor remainder discussed in Unit 5.

## P2. Optimization — the classic box

**A box with a square base and open top must hold $32\,000\ \text{cm}^3$.
Minimize the material used.**

Let base side $x$, height $h$. Volume constraint $x^2h=32000\Rightarrow h=32000/x^2$.
Surface area (base + 4 sides):

$$
A(x)=x^2+4xh=x^2+4x\cdot\frac{32000}{x^2}=x^2+\frac{128000}{x}.
$$

Set $A'(x)=2x-\dfrac{128000}{x^2}=0\Rightarrow x^3=64000\Rightarrow x=40$.
Since $A''(x)=2+\dfrac{256000}{x^3}>0$, this is a minimum. Then $h=32000/1600=20$,
and $A(40)=1600+3200=4800\ \text{cm}^2$.

## P3. Related rates — the sliding ladder

**A 10 ft ladder leans on a wall; the base slides out at $1\ \text{ft/s}$.
How fast is the top sliding down when the base is 6 ft from the wall?**

With $x^2+y^2=100$, differentiate in time: $2x\dot x+2y\dot y=0$, so
$\dot y=-\dfrac{x\dot x}{y}$. At $x=6$, $y=\sqrt{100-36}=8$, $\dot x=1$:

$$
\dot y=-\frac{6\cdot1}{8}=-\frac34\ \text{ft/s}.
$$

The top descends at $0.75\ \text{ft/s}$ (negative = downward).

## P4. Newton's method

**Use Newton's method to find the positive root of $f(x)=x^2-2$, starting at
$x_0=1$, and explain the convergence rate.**

The iteration $x_{n+1}=x_n-\dfrac{x_n^2-2}{2x_n}=\dfrac12\!\left(x_n+\dfrac{2}{x_n}\right)$
(the Babylonian square-root map) gives

| $n$ | $x_n$ | $|x_n-\sqrt2|$ |
|---|---|---|
| 0 | 1.000000000000 | $4.1\times10^{-1}$ |
| 1 | 1.500000000000 | $8.6\times10^{-2}$ |
| 2 | 1.416666666667 | $2.5\times10^{-3}$ |
| 3 | 1.414215686275 | $2.1\times10^{-6}$ |
| 4 | 1.414213562375 | $1.6\times10^{-12}$ |

The error is *squared* each step (quadratic convergence): near a simple root
$e_{n+1}\approx\dfrac{f''}{2f'}e_n^2$. `roots.newton` reproduces this table and
reaches machine precision in 5 iterations, versus 39 for bisection (see
`results/differentiation.json`).

## P5. Mean Value Theorem

**Show that $|\sin a-\sin b|\le|a-b|$ for all real $a,b$.**

$\sin$ is differentiable everywhere, so by the MVT there is a $c$ between $a$ and
$b$ with $\sin a-\sin b=\cos c\,(a-b)$. Since $|\cos c|\le1$,

$$
|\sin a-\sin b|=|\cos c|\,|a-b|\le|a-b|.
$$

So $\sin$ is $1$-Lipschitz — a fact the MVT delivers in one line.
