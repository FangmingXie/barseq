# Plan: setup, download, first exploration (2026-12-03)

1. Adapt scomics CLAUDE.md into this repo (structure, env, coding style, fail-fast, install rules).
2. Create conda env `barseq` from environment.yml (snapshot to env/ first). User runs `synapse login`.
3. Download Synapse syn77214049 to `local_data/raw/majeed2026_barseq2/` (gitignored).
4. `scripts/00_explore_dataset.py`: inventory files, load each table/AnnData, report shapes, columns,
   dtypes, missingness, key categories; a few quick figures to `local_data/fig/`.
5. Write findings to `report/00_dataset_exploration.md`.
