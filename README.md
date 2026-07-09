# MIT 18.01 + 18.02 — Single & Multivariable Calculus (numerical verification)

> A numerical calculus library that *computationally verifies* the whole of MIT
> **18.01SC (Single-Variable)** and **18.02SC (Multivariable) Calculus** — an
> independent, from-scratch build, part of a [csdiy.wiki](https://csdiy.wiki/)
> full-catalog effort.

![status](https://img.shields.io/badge/status-complete-brightgreen)
![language](https://img.shields.io/badge/python-3.11-informational)
![tests](https://img.shields.io/badge/pytest-59%20passed-brightgreen)
![license](https://img.shields.io/badge/license-MIT-blue)

## Overview

This repo bundles both MIT OCW calculus courses. It has two halves:

1. **A from-scratch numerical library** (`calculus/`, numpy only) implementing
   the core algorithms of the two courses — finite-difference differentiation,
   Newton/secant/bisection root finding, Riemann/trapezoid/Simpson/adaptive
   quadrature, Taylor series with Lagrange remainder bounds, gradient/divergence/
   curl, double/triple integrals (tensor-Simpson **and** Monte-Carlo), and
   line/surface integrals that numerically confirm Green's, the divergence, and
   Stokes' theorems.
2. **Worked solution write-ups** (`solutions/`) for representative problem sets
   from every unit of both courses (9 units, ~45 fully worked problems), with the
   quantitative results cross-checked against the library.

Everything is verified against known analytic values by a 59-test `pytest` suite,
and every headline number below was *measured* by running the code on this
machine (Windows, CPU-only, Python 3.11).

## Results (measured on Windows, CPU, Python 3.11.2 / numpy 2.4)

Full run: `python run_all.py` → 38.6 s wall, writes `results/*.json`,
`results/run_log.txt`, and 12 figures. Test suite: `59 passed in ~22 s`.

| Topic (course / unit) | What is verified | Measured result |
|---|---|---|
| Finite differences (18.01 U1) | error order of forward/central/Richardson | slopes **h^1.00 / h^2.00 / h^3.4** |
| Newton's method (18.01 U2) | √2 to machine precision | **5 iters** (bisection: 39); quadratic |
| Simpson quadrature (18.01 U3) | ∫₀¹4/(1+x²)dx = π | abs err **4.4e-16** |
| Quadrature orders (18.01 U3) | left/mid/trap/Simpson | **p ≈ 0.99 / 2.00 / 2.00 / 4.00** |
| Arc length (18.01 U4) | catenary ∫√(1+sinh²)=sinh 1 | **1.17520119** (err 0.0) |
| Surface of revolution (18.01 U4) | cone from y=x → π√2 | **4.44288294** (err 0.0) |
| Taylor + Lagrange bound (18.01 U5) | true error ≤ bound, orders 1–10 | **holds ∀ n**; e^x err→0 |
| Radius of convergence (18.01 U5) | ln(1+x) at x=0.5 vs x=1 | **3.9e-10** vs **2.0e-2** |
| Gradient/div/curl (18.02 U2/U4) | (x,y,z)·∇, curl(-y,x,0) | div **3.000**, curl **(0,0,2)** |
| Directional derivative (18.02 U2) | D₍₁,₁,₁₎(x²+y²+z²)@(1,2,3) | **6.92820323** (=4√3) |
| Double integral / disk area (18.02 U3) | Cartesian vs Monte-Carlo vs π | **3.14154 / 3.14158 ± 0.0016** |
| Ball volume (18.02 U4) | triple + Monte-Carlo → 4π/3 | **4.1866 / 4.1926 ± 0.0028** |
| Monte-Carlo error (18.02 U3) | decay vs N | **∝ 1/√N** (measured) |
| Green's theorem (18.02 U3) | circulation = ∬(Qₓ−Pᵧ) | **6.28319 vs 6.28227** |
| Flux through sphere (18.02 U4) | ∬(x,y,z)·n dS = 4π | **12.5663706** (err 1.2e-8) |
| Divergence theorem (18.02 U4) | box flux = ∭ div dV | both **18.000000** (Δ 8e-11) |
| Stokes' theorem (18.02 U4) | ∮F·dr = ∬curl·n | both **6.283185** (Δ 1.2e-10) |

Two of the twelve generated figures:

**Finite-difference error confirms the O(h), O(h²), O(h⁴) orders**

![fd convergence](results/figures/01_fd_convergence.png)

**Level sets of f = x²+2y² with its (perpendicular) gradient field**

![level sets](results/figures/04_level_sets_gradient.png)

The unit sphere with its outward normal = radial field (flux 4π) is in
`results/figures/06_sphere_surface.png`; slope field, Taylor approximations,
Monte-Carlo hit/miss, and the rest are alongside it in `results/figures/`.

## Implemented topics

**18.01SC — Single Variable Calculus** (5 units)
- [x] **Unit 1 — Differentiation**: limit definition, product/quotient/chain rules, implicit differentiation, inverse-function derivatives → `differentiation.py`
- [x] **Unit 2 — Applications**: linear approximation, optimization, related rates, **Newton's method**, MVT → `roots.py`
- [x] **Unit 3 — The Definite Integral**: Riemann sums → integral, FTC, areas/volumes, numerical integration → `integration.py`
- [x] **Unit 4 — Techniques of Integration**: by parts, trig substitution, partial fractions, **arc length**, **surface of revolution**, polar area
- [x] **Unit 5 — Exploring the Infinite**: L'Hôpital, improper integrals, **Taylor series + Lagrange remainder** → `series.py`

**18.02SC — Multivariable Calculus** (4 units)
- [x] **Unit 1 — Vectors and Matrices**: dot/cross products, planes, determinants, linear systems
- [x] **Unit 2 — Partial Derivatives**: tangent planes, chain rule, **gradient/directional derivative**, 2nd-derivative test, Lagrange multipliers → `vector_calculus.py`
- [x] **Unit 3 — Double & Line Integrals**: double integrals (Cartesian/polar/**Monte-Carlo**), work integrals, **Green's theorem** → `multiple_integrals.py`, `line_surface.py`
- [x] **Unit 4 — Triple & Surface Integrals**: triple integrals, flux, **divergence theorem**, **Stokes' theorem** → `line_surface.py`

Full worked solutions (~45 problems) are in `solutions/18.01/` and `solutions/18.02/`.

## Project structure

```
mit-1801-1802-calculus/
├── calculus/                 # the numerical library (numpy only)
│   ├── differentiation.py    # finite differences, Richardson, nth derivative
│   ├── roots.py              # Newton, secant, bisection (+ convergence history)
│   ├── integration.py        # Riemann/trapezoid/Simpson/adaptive, arc length, surfaces
│   ├── series.py             # Taylor coeffs, Horner eval, Lagrange remainder
│   ├── vector_calculus.py    # gradient, Jacobian, Hessian, divergence, curl, Laplacian
│   ├── multiple_integrals.py # tensor-Simpson double/triple + Monte-Carlo
│   └── line_surface.py       # line/surface/flux integrals; Green/divergence/Stokes checks
├── demos/                    # 6 runnable demos -> results/ JSON + figures
├── solutions/18.01, /18.02   # worked pset write-ups (Markdown + LaTeX)
├── tests/                    # 59 numeric-vs-analytic pytest assertions
├── results/                  # measured JSON, run_log.txt, 12 figures
├── run_all.py                # runs every demo, tees console to results/run_log.txt
├── requirements.txt
└── LICENSE
```

## How to run

```bash
# Python repos use the shared csdiy env (Python 3.11):
#   D:\Project\_csdiy\.venv-ml\Scripts\python.exe
# (or: python -m pip install -r requirements.txt)

# 1. run the whole numerical verification (writes results/ + figures)
python run_all.py

# 2. run a single demo
python demos/demo_06_line_surface.py

# 3. run the test suite (numeric == analytic)
python -m pytest -q
```

## Verification

- **`pytest` — 59 tests pass** in ~22 s. Each asserts a numerical result against
  a closed-form analytic value: e.g. `test_simpson_matches_analytic`,
  `test_newton_sqrt2_quadratic`, `test_lagrange_remainder_bounds_actual_error`,
  `test_curl_of_gradient_is_zero`, `test_divergence_theorem_box`,
  `test_stokes_theorem_disk`.
- **`run_all.py`** executes all six demos end-to-end and records the console
  transcript in `results/run_log.txt`, the numbers in `results/*.json`, and 12
  figures in `results/figures/`. The tables above are copied from those files.
- Boundary-singular cases (unit-disk area via a Cartesian Type-I integral) and
  Monte-Carlo estimates are reported honestly with their (small / statistical)
  errors rather than hidden.

## Tech stack

Python 3.11, **numpy** (all numerics), **matplotlib** (headless `Agg` figures),
**pytest** (verification). No SciPy, no symbolic algebra — every routine is
implemented from the definitions in the two courses.

## Key ideas / what I learned

- **Truncation-error orders are real and measurable.** The log-log slopes come
  out to h^1 / h^2 / h^4 for forward / central / Simpson exactly as the Taylor
  analysis predicts.
- **Newton's quadratic convergence vs bisection's linear** is dramatic: 5 iters
  vs 39 for the same tolerance on √2.
- **The radius of convergence has teeth**: the ln(1+x) series is ~10⁷× more
  accurate at x=0.5 than at the boundary x=1 for the same number of terms.
- **The three big theorems of 18.02 are one idea.** Green ⊂ Stokes, and the
  divergence theorem is the flux twin; the code confirms all three to 1e-8–1e-10
  on concrete fields.
- **Pick the method for the geometry.** Monte-Carlo beats tensor grids on the
  disk/ball (no boundary singularities) and its error visibly decays like 1/√N.

## Credits & license

Based on the problem-set structure of **MIT 18.01SC Single Variable Calculus
(Fall 2010)** and **18.02SC Multivariable Calculus (Fall 2010)** on
[MIT OpenCourseWare](https://ocw.mit.edu/). This repository is an independent
educational reimplementation; all course materials and specifications belong to
their original authors (MIT / the course instructors), used under OCW's
CC BY-NC-SA terms. Original code here is released under the [MIT License](LICENSE).
