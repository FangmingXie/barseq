# CLAUDE.md: barseq

Analysis code for BARseq data. Project context (question, plan, log, literature, data pointers) lives in the research hub at `research-hub/projects/barseq/`; read its `README.md` and `plan.md` first.

## Layout
- `src/barseq/`: reusable code; `scripts/`: runnable analyses; `notebooks/`: exploration.
- Environment: `environment.yml` (conda env `barseq`). Add dependencies there.

## Data
- Never commit data, model weights or secrets. Data path comes from the `BARSEQ_DATA` environment variable (see `src/barseq/paths.py`).
- Dataset: processed axonal BARseq2 (Majeed et al. 2026), Synapse `syn77214049`.

## Conventions
- The upstream pipeline `chenxy877/barseq-processing` is only linked to, not vendored or forked.
- Record notable results and decisions in the hub's `projects/barseq/log.md`.
