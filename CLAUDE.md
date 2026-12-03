# CLAUDE.md: barseq

Analysis code for BARseq data. Project context (question, plan, log, literature, data pointers) lives in the research hub at `research-hub/projects/barseq/` (not on this machine yet); until it's available, plans go in `plan/` and write-ups in `report/`.

## Repository Structure

```
barseq/
├── CLAUDE.md
├── README.md
├── environment.yml        # conda env `barseq`; add dependencies here
├── pyproject.toml
├── env/                   # package-list snapshots taken before installing anything
├── local_data/            # data and outputs (gitignored)
│   ├── raw/                  # downloaded inputs (deleted after export; re-download to rerun 00/02)
│   ├── res/                  # results (computed data - csv, parquet, etc)
│   └── fig/                  # visualization (png, html, etc)
├── note/                  # reference notes (e.g. dataset data dictionaries)
├── plan/                  # plans
├── report/                # implementation and results write-ups
├── notebooks/             # exploration
├── scripts/               # runnable analyses
└── src/
    └── barseq/            # reusable code
        ├── __init__.py
        ├── io.py          # .mat readers (mat-io)
        └── paths.py       # repo-relative data paths (local_data/...)
```

## Data
- Dataset: processed axonal BARseq2 (Majeed et al. 2026), Synapse `syn77214049`.
- **Use the core export** in `local_data/res/02_export_core/` (`barseq.paths.CORE_DIR`): `cohort.h5ad`, `cohort_rolonies.csv.gz`, `cells.h5ad`, `pseudotime_it.csv.gz`, `ref/`. Written by `scripts/02_export_core.py`, documented in `report/02_export_core.md`; the paper cohort is `cohort.obs.nm1_qc_pass` (1,448).
- The original download (MATLAB package) was deleted after export. To rerun scripts 00/02, re-download and unzip to `local_data/raw/majeed2026_barseq2/extracted/`; read `.mat` files with `barseq.io.load_var`.
- Data dictionary: `note/majeed2026_data_tables.md`.
- Never commit data, model weights or secrets. `local_data/` is gitignored.
- Code finds data through `src/barseq/paths.py`, which resolves `<repo>/local_data`.

## Environment
- Use the conda env `barseq`: run any python script with `conda run -n barseq`.
- For heavy-lifting scripts, run unbuffered at both levels so output streams in real time: `conda run --no-capture-output -n barseq python -u <script>.py`.

## Git
- `main`: active development branch.

## Conventions
- The upstream pipeline `chenxy877/barseq-processing` is only linked to, not vendored or forked.
- Record notable results and decisions in `report/` (and in the hub's `projects/barseq/log.md` once it's available).

## Coding styles
- Define all file paths (input and output files) at the beginning of each script where possible. Store them in capitalized variables.

**Simplify Relentlessly**: Remove complexity aggressively. The simplest design that works is usually best.

#### Fail-Fast, No Fallbacks
- **No Silent Fallbacks**: Code must fail immediately when expected conditions aren't met. Silent fallback behavior masks bugs and makes systems unpredictable.
- **Explicit Error Messages**: When something goes wrong, stop with a clear error message that says what failed and what was expected.
- **Example**: `raise ValueError(f"Required file {path} not found")` instead of falling back to some other file.

### ⚠️ **IMPORTANT: Breaking Changes Encouraged**
This is a young research codebase with no external users:
- **Breaking changes are encouraged** when they follow best practices.
- **No backward compatibility constraints**: optimize for clean architecture.
- **Clean module organization**: each module has a single, clear purpose.

## Claude Code Automation Rules
- When operating in Plan Mode, ALWAYS save the finalized implementation plan as a distinct markdown file under `plan/` before ending the turn.
- Never make modifications while Plan Mode is active.

## ⚠️ **IMPORTANT: Installing a package**
- Do not install new packages without explicitly asking permission first.
- Before installing anything new, save a copy of the current package list under `env/`.
- Always try conda first, and pip only after that.
