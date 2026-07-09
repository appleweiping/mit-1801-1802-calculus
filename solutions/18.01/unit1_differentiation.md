# 18.01 Unit 1 — Differentiation (worked solutions)

Representative problems from the Unit 1 problem sets: the limit definition of the
derivative, the differentiation rules, implicit differentiation, and derivatives
of inverse functions. Numerical cross-checks live in
`calculus/differentiation.py` and `demos/demo_01_differentiation.py`.

---

## P1. Derivative from the definition

**Compute $f'(x)$ for $f(x)=\sqrt{x}$ directly from the difference quotient.**

$$
f'(x)=\lim_{h\to0}\frac{\sqrt{x+h}-\sqrt{x}}{h}
=\lim_{h\to0}\frac{(\sqrt{x+h}-\sqrt{x})(\sqrt{x+h}+\sqrt{x})}{h(\sqrt{x+h}+\sqrt{x})}
=\lim_{h\to0}\frac{h}{h(\sqrt{x+h}+\sqrt{x})}
=\frac{1}{2\sqrt{x}}.
$$

The rationalizing trick removes the $0/0$ form. At $x=1$, $f'(1)=\tfrac12$; the
central difference in `differentiation.central_difference(np.sqrt, 1.0)` returns
$0.5000000\ldots$, agreeing to $10^{-6}$.

## P2. Product, quotient and chain rules

**Differentiate $g(x)=\dfrac{x^2\sin x}{1+x^2}$.**

Write $g=\dfrac{u}{w}$ with $u=x^2\sin x$, $w=1+x^2$. By the product rule
$u'=2x\sin x+x^2\cos x$, and $w'=2x$. The quotient rule gives

$$
g'(x)=\frac{u'w-uw'}{w^2}
=\frac{(2x\sin x+x^2\cos x)(1+x^2)-x^2\sin x\,(2x)}{(1+x^2)^2}.
$$

Expanding the numerator and cancelling the $2x^3\sin x$ terms:

$$
g'(x)=\frac{2x\sin x+x^2\cos x+x^4\cos x}{(1+x^2)^2}
=\frac{2x\sin x+x^2(1+x^2)\cos x}{(1+x^2)^2}.
$$

## P3. Implicit differentiation — the folium of Descartes

**Find the tangent line to $x^3+y^3=9xy$ at $(2,4)$.**

Differentiate implicitly in $x$ (treat $y=y(x)$):

$$
3x^2+3y^2y'=9y+9xy'
\;\Longrightarrow\;
y'(3y^2-9x)=9y-3x^2
\;\Longrightarrow\;
y'=\frac{9y-3x^2}{3y^2-9x}=\frac{3y-x^2}{y^2-3x}.
$$

At $(2,4)$: $y'=\dfrac{3(4)-4}{16-6}=\dfrac{8}{10}=\dfrac45$. The tangent line is

$$
y-4=\tfrac45(x-2)\quad\Longleftrightarrow\quad y=\tfrac45x+\tfrac{12}{5}.
$$

## P4. Derivative of an inverse function

**Show $\dfrac{d}{dx}\arcsin x=\dfrac{1}{\sqrt{1-x^2}}$ for $|x|<1$.**

Let $y=\arcsin x$, so $\sin y=x$ with $y\in(-\tfrac\pi2,\tfrac\pi2)$.
Differentiating $\sin y=x$: $\cos y\,y'=1$, hence $y'=1/\cos y$. On this branch
$\cos y=\sqrt{1-\sin^2 y}=\sqrt{1-x^2}>0$, so

$$
\frac{d}{dx}\arcsin x=\frac{1}{\sqrt{1-x^2}}.
$$

This is the general inverse-function rule $(f^{-1})'(x)=1/f'(f^{-1}(x))$ in
action, the same identity `roots.newton` exploits when it uses $f'$ to invert
$f$ near a root.

## P5. A limit that is secretly a derivative

**Evaluate $\displaystyle\lim_{x\to0}\frac{e^{3x}-1}{x}$.**

This is $\left.\dfrac{d}{dx}e^{3x}\right|_{x=0}$ by the definition of the
derivative at $0$ (since $e^{3\cdot0}=1$). As $\dfrac{d}{dx}e^{3x}=3e^{3x}$, the
limit equals $3e^{0}=3$.
