"""Repo-relative data paths. All data lives under <repo>/local_data (gitignored)."""
from pathlib import Path

REPO_DIR = Path(__file__).resolve().parents[2]
LOCAL_DATA_DIR = REPO_DIR / "local_data"
RAW_DIR = LOCAL_DATA_DIR / "raw"
RES_DIR = LOCAL_DATA_DIR / "res"
FIG_DIR = LOCAL_DATA_DIR / "fig"
MAJEED26_DIR = RAW_DIR / "majeed2026_barseq2"
MAJEED26_DATA_DIR = MAJEED26_DIR / "extracted" / "data"  # unzipped scripts.zip -> data/
CORE_DIR = RES_DIR / "02_export_core"  # analysis-ready exports (scripts/02_export_core.py)
