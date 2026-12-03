"""Readers for the Majeed et al. 2026 MATLAB package (one variable per .mat file)."""
from pathlib import Path

import numpy as np

from matio import load_from_mat


def load_var(path: Path, name: str = "val"):
    """Load one variable from a .mat file (v5 or v7.3, incl. MATLAB string/table objects)."""
    if not path.exists():
        raise FileNotFoundError(f"Missing MAT file: {path}")
    out = load_from_mat(str(path), variable_names=[name])
    if name not in out:
        raise KeyError(f"Variable '{name}' not in {path}; found {list(out)}")
    return out[name]


def struct_to_dict(s) -> dict:
    """Turn a 1x1 MATLAB struct (numpy structured array) into {field: value}."""
    if s.shape != (1, 1):
        raise ValueError(f"Expected a 1x1 struct, got shape {s.shape}")
    return {k: s[k][0, 0] for k in s.dtype.names}


def to_str(x) -> np.ndarray:
    """Flatten decoded MATLAB strings / cellstr (elements may be nested 1-element arrays; empty -> "")."""
    out = []
    for v in np.asarray(x, dtype=object).ravel():
        while isinstance(v, np.ndarray):
            v = v.ravel()[0] if v.size else ""
        out.append(str(v))
    return np.array(out, dtype=object)
