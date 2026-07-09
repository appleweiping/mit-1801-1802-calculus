# 18.02 Unit 1 — Vectors and Matrices (worked solutions)

Dot and cross products, planes and lines, determinants, and linear systems.

---

## P1. Dot product — angle and projection

**For $\mathbf a=\langle1,2,2\rangle$, $\mathbf b=\langle3,0,4\rangle$, find the
angle between them and the scalar projection of $\mathbf a$ onto $\mathbf b$.**

$\mathbf a\cdot\mathbf b=1\cdot3+2\cdot0+2\cdot4=11$, $|\mathbf a|=3$,
$|\mathbf b|=5$. So

$$
\cos\theta=\frac{\mathbf a\cdot\mathbf b}{|\mathbf a||\mathbf b|}=\frac{11}{15},
\qquad\theta=\arccos\tfrac{11}{15}\approx42.8^\circ.
$$

Scalar projection of $\mathbf a$ on $\mathbf b$:
$\operatorname{comp}_{\mathbf b}\mathbf a=\dfrac{\mathbf a\cdot\mathbf b}{|\mathbf b|}=\dfrac{11}{5}=2.2.$

## P2. Cross product — area and normal

**Find the area of the triangle with vertices $A(1,0,0)$, $B(0,2,0)$, $C(0,0,3)$
and a normal to its plane.**

$\vec{AB}=\langle-1,2,0\rangle$, $\vec{AC}=\langle-1,0,3\rangle$.

$$
\vec{AB}\times\vec{AC}=\begin{vmatrix}\mathbf i&\mathbf j&\mathbf k\\-1&2&0\\-1&0&3\end{vmatrix}
=\langle6,3,2\rangle.
$$

Area $=\tfrac12|\langle6,3,2\rangle|=\tfrac12\sqrt{36+9+4}=\tfrac12\cdot7=\tfrac72.$
A plane normal is $\langle6,3,2\rangle$, giving the plane $6x+3y+2z=6$.

## P3. Equation of a plane through three points

**Find the plane through $A(1,0,0)$, $B(0,2,0)$, $C(0,0,3)$ (continuing P2).**

Using normal $\mathbf n=\langle6,3,2\rangle$ and point $A$:
$6(x-1)+3(y-0)+2(z-0)=0\Rightarrow 6x+3y+2z=6$, i.e. the intercept form
$\tfrac{x}{1}+\tfrac{y}{2}+\tfrac{z}{3}=1$. Consistent with the intercepts
$(1,0,0),(0,2,0),(0,0,3)$.

## P4. Determinant and the scalar triple product (volume)

**Compute the volume of the parallelepiped spanned by
$\mathbf u=\langle1,0,0\rangle,\ \mathbf v=\langle1,1,0\rangle,\ \mathbf w=\langle1,1,1\rangle$.**

$$
V=|\det[\mathbf u\ \mathbf v\ \mathbf w]|=
\left|\begin{vmatrix}1&1&1\\0&1&1\\0&0&1\end{vmatrix}\right|=|1\cdot1\cdot1|=1.
$$

The matrix is upper triangular, so the determinant is the product of the
diagonal. (This is the Jacobian intuition reused when triple integrals change
variables in Unit 4.)

## P5. Solving a linear system by elimination

**Solve $\begin{cases}x+y+z=6\\ 2y+5z=-4\\ 2x+5y-z=27\end{cases}$.**

Subtract $2\times$(eq1) from eq3: $(2x+5y-z)-(2x+2y+2z)=27-12\Rightarrow 3y-3z=15\Rightarrow y-z=5$.
With eq2 $2y+5z=-4$: from $y=z+5$, $2(z+5)+5z=-4\Rightarrow7z=-14\Rightarrow z=-2$,
then $y=3$, and $x=6-y-z=6-3+2=5$. Solution $(x,y,z)=(5,3,-2)$ (verifies in all
three equations).
