"""Locate data outside the repo via the BARSEQ_DATA environment variable."""
import os
from pathlib import Path


def data_dir() -> Path:
    """Return the data directory set by $BARSEQ_DATA."""
    path = os.environ.get("BARSEQ_DATA")
    if not path:
        raise RuntimeError("Set BARSEQ_DATA to the directory holding BARseq data.")
    return Path(path).expanduser()
