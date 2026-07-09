"""calculus -- a small, dependency-light numerical library that verifies the
computations of MIT 18.01 (single-variable) and 18.02 (multivariable) calculus.

Everything here is implemented from scratch on top of numpy: finite-difference
differentiation, Newton/secant/bisection root finding, Riemann/trapezoid/Simpson
and adaptive integration, Taylor-series evaluation with Lagrange remainder bounds,
gradient/divergence/curl vector calculus, double/triple integrals (tensor-Simpson
and Monte-Carlo), and line/surface integrals with numerical checks of Green's,
Stokes' and the divergence theorem.

The point of the library is not to be fast but to be *correct and checkable*:
every routine has an analytic counterpart it is tested against in ``tests/``.
"""

from . import differentiation
from . import roots
from . import integration
from . import series
from . import vector_calculus
from . import multiple_integrals
from . import line_surface

__all__ = [
    "differentiation",
    "roots",
    "integration",
    "series",
    "vector_calculus",
    "multiple_integrals",
    "line_surface",
]

__version__ = "1.0.0"
