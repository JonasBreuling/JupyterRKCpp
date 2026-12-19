"""Small helpers for the course notebooks: reading CSV files and printing checks.

All building and running is done with the real commands (g++, cmake, ./build/...),
in the terminal or with ! in a notebook cell.
"""
import os
import pathlib

_local_bin = str(pathlib.Path.home() / ".local" / "bin")  # pip installs cmake/ninja here
if _local_bin not in os.environ["PATH"].split(os.pathsep):
    os.environ["PATH"] = _local_bin + os.pathsep + os.environ["PATH"]


def load_csv(name):
    """Read a CSV file with a header line into a numpy structured array (columns by name)."""
    import numpy as np
    return np.genfromtxt(name, delimiter=",", names=True, dtype=None, encoding="utf-8")


def check(condition, message):
    """Print a green tick or a red cross."""
    print(("✅ " if condition else "❌ ") + message)
    return bool(condition)

