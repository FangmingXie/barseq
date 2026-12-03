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


def read_nrrd(path: Path) -> np.ndarray:
    """Read a gzip/raw-encoded NRRD volume; axes returned in NRRD 'sizes' order (fastest axis first)."""
    import gzip

    raw = Path(path).read_bytes()
    sep = raw.index(b"\n\n")
    header = dict(l.split(": ", 1) for l in raw[:sep].decode().splitlines()[1:] if ": " in l)
    dtypes = {"unsigned int": "<u4", "uint32": "<u4", "uint16": "<u2", "unsigned short": "<u2",
              "uint8": "u1", "unsigned char": "u1", "float": "<f4", "double": "<f8"}
    if header["type"] not in dtypes:
        raise ValueError(f"Unsupported NRRD type {header['type']} in {path}")
    if header.get("endian", "little") != "little":
        raise ValueError(f"Only little-endian NRRD supported: {path}")
    body = raw[sep + 2:]
    if header["encoding"] == "gzip":
        body = gzip.decompress(body)
    elif header["encoding"] != "raw":
        raise ValueError(f"Unsupported NRRD encoding {header['encoding']} in {path}")
    sizes = [int(s) for s in header["sizes"].split()]
    # NRRD lists the fastest axis first; numpy C-order wants it last -> reverse, then transpose back
    return np.frombuffer(body, dtype=dtypes[header["type"]]).reshape(sizes[::-1]).transpose()
