# Plan: export analysis-ready core data, then drop the raw download (2026-12-03)

Written retroactively; the plan was agreed in conversation before running the script. Results are in `report/02_export_core.md`.

## Goal
Turn the Majeed et al. 2026 MATLAB package (Synapse `syn77214049`, 41 GB unzipped) into a small set of analysis-ready files. After that, no downstream script reads `.mat` files and the raw download can be deleted.

## What to keep vs. drop
See `note/majeed2026_data_tables.md`, section "What downstream analysis needs vs. what is redundant".
- **Keep:**
  - `proj_neurons_cohort.mat` (expression, labels, position, projection matrices, per-neuron rolony tables, QC);
  - about 15 fields of `cc_cells_all_canon/` (background population);
  - CCF lookups and flatmap files;
  - the IT pseudotime table;
  - the ABC Harmony predictions;
  - package docs and licence.
- **Drop:**
  - `cc_bc_combined_canon/`, `cc_rolonies_all_canon/` and `conn_dedup.mat` (matching and QC internals);
  - soma barcode fields, imaging bookkeeping and region-name files (derivable from `CCFano`);
  - the empty `angle`/`depth` fields and the `*_joint` taxonomy;
  - paper-panel-only reference data.

## Steps
1. Install `anndata` (conda; snapshot `env/` first; add it to `environment.yml`).
2. Write `scripts/02_export_core.py`, with outputs in `local_data/res/02_export_core/` (`barseq.paths.CORE_DIR`):
   - `cohort.h5ad`: all 1,512 stored neurons × 109 genes (5 `unused-*` codebook slots dropped). obs: labels, CCF / streamline position, QC flags and metrics, with `nm1_qc_pass` → paper cohort of 1,448. obsm: `proj_area` / `proj_parent` with names in uns.
   - `cohort_rolonies.csv.gz`: the concatenated `pn.rolonies` tables plus `uid`.
   - `cells.h5ad`: all 6.87 M cells × 109 genes. Light obs: brain, slice, CCF, region, labels, flags, `cohort_row`.
   - `pseudotime_it.csv.gz`, plus copies in `ref/`, `abc_mapping/` and `source_docs/`.
   - Use CSV instead of parquet (no `pyarrow` in the env).
3. Verify against the source `.mat` files before deleting:
   - shapes and known counts (1,512 / 1,448 / 836; 12,293 / 10,616 barcoded / verified);
   - exact expression and projection totals;
   - rolony rows per neuron equal `n_rolonies`;
   - the paper criteria hold for all qc-pass neurons;
   - cohort ↔ cells cross-links round-trip;
   - CCF ranges are sane.
4. Delete `local_data/raw/majeed2026_barseq2/` (`scripts.zip` + `extracted/`).
5. Document it: `report/02_export_core.md`, plus updates to the note, CLAUDE.md and README pointing downstream work at `CORE_DIR`.
