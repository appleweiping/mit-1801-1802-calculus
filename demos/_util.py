"""Shared helpers for the demo scripts: path bootstrap, headless matplotlib,
and JSON result writing."""

from __future__ import annotations

import json
import os
import sys

# Make the repo root importable when a demo is run directly.
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import matplotlib

matplotlib.use("Agg")  # headless: never opens a window
import matplotlib.pyplot as plt  # noqa: E402

RESULTS = os.path.join(_ROOT, "results")
FIGURES = os.path.join(RESULTS, "figures")
os.makedirs(FIGURES, exist_ok=True)


def save_json(name: str, data: dict) -> str:
    path = os.path.join(RESULTS, name)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2)
    return path


def savefig(fig, name: str) -> str:
    path = os.path.join(FIGURES, name)
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)
    return path


def banner(title: str) -> None:
    print("=" * 70)
    print(title)
    print("=" * 70)
