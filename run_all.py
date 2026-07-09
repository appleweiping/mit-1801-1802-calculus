"""Run every demo end-to-end, tee-ing console output to results/run_log.txt.

Usage:
    D:\\Project\\_csdiy\\.venv-ml\\Scripts\\python.exe run_all.py
"""

from __future__ import annotations

import io
import os
import sys
import time
from contextlib import redirect_stdout

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "demos"))

import demo_01_differentiation
import demo_02_integration
import demo_03_series
import demo_04_vector_fields
import demo_05_multiple_integrals
import demo_06_line_surface

DEMOS = [
    demo_01_differentiation,
    demo_02_integration,
    demo_03_series,
    demo_04_vector_fields,
    demo_05_multiple_integrals,
    demo_06_line_surface,
]


def main():
    buf = io.StringIO()
    t0 = time.time()
    with redirect_stdout(buf):
        print("MIT 18.01 + 18.02 calculus -- numerical verification run")
        print("python:", sys.version.split()[0])
        for mod in DEMOS:
            mod.main()
            print()
        print(f"TOTAL wall time: {time.time() - t0:.1f} s")
    text = buf.getvalue()
    sys.stdout.write(text)
    with open(os.path.join(ROOT, "results", "run_log.txt"), "w", encoding="utf-8") as fh:
        fh.write(text)


if __name__ == "__main__":
    main()
