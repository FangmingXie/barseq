# 00. Dataset exploration: Majeed et al. 2026 axonal BARseq2 (2026-12-03)

Script: `scripts/00_explore_dataset.py`. Outputs: `local_data/res/00_explore/` (summary.txt, CSVs) and `local_data/fig/00_explore/`.

## What the download is

Synapse `syn77214049` holds a single 11.4 GB `scripts.zip`. It is the authors' MATLAB reproducibility package (code + data, 31 GB unzipped), not an AnnData/h5ad. Data is split into one variable per `.mat` file, mixing MATLAB v5 and v7.3 (HDF5). Labels such as cell-type names, brain ids and uids are MATLAB `string` objects, and the pseudotime file is a MATLAB `table`. scipy and h5py can't decode those, so we read with `mat-io` (`barseq.io.load_var`). The package's own Python scripts only read MATLAB-exported intermediates, so they don't help without MATLAB.

The package's own docs, `data/SEED_DATA.md` and `data/EXTERNAL_DATA.md`, are the best data dictionary.

## Core objects

| Object | Size | Notes |
|---|---|---|
| Cells (`cc_cells_all_canon/`) | 6,866,714 cells x 114 genes | 109 real genes + 5 `unused-*` slots. Includes positions, CCF / streamline coordinates, `subclass`/`clust` labels (46 / 185 names; idx 0 = unassigned) and soma barcodes. Flags: `is_barcoded`, `verified_isbc`, `tx_hq`, `in_cohort` |
| Rolonies (`cc_bc_combined_canon/`) | 23,270,635 axonal barcode rolonies | 15-nt sequence (values 1-4), CCF coords/structure, intensity, quality. Brain 777552: 15.95 M over 64 slices; 824690: 7.32 M over 48 |
| Linkage (`conn_dedup.mat`) | cells x rolonies, sparse | Several filtering stages: `mat` 12.6 M links → `barseq_mat` 10.7 M → `unique_mat` 160 k → `unique_mat_nodendrite` 86 k → `..._compfilt` 81 k |
| Cohort (`proj_neurons_cohort.mat`) | 1,512 neurons; 1,448 pass `nm1_qc_pass` | Matches the README cohort (777552: 1,035; 824690: 413). Has `proj_mat` (x 429 fine areas), `proj_matparent` (x 126 parent areas), per-neuron rolony tables, expression, labels and contralateral metrics |
| Pseudotime (`xco04_pseudotime/`) | 140,457 cells x 44 cols | IT subclasses only (subclass_idx 1-4: L2/3, L4/5, L5, L6 IT). Includes pseudotime, UMAP and 20 PCs, CCF, depth, layer |

## Observations

- **Brain 824690 was imaged in two batches.** At the cell level its `brain_name` is split into `824690_20251015` and `824690_20251106`; at the rolony and cohort level it is just `824690`.
- **Barcoded cells are rare.** 12,293 cells are barcoded and 10,616 have a verified soma barcode, out of 6.9 M. Only 1,512 neurons make it into the cohort, the QC'd projection set.
- **Expression is sparse.** Median 37 counts and 22 genes per cell; 1.0 M cells have zero counts. 2.53 M cells (37%) have no subclass (`unassigned`).
- **Which label fields to use.** Plain `subclass`/`clust` (and `*_idx`) are the authors' INFERRED taxonomy; `*_joint` is a reference joint clustering. Index 0 = `NA`, and names are indexed 1-based. Per the package loaders, `tx_hq` ⟺ `1 <= subclass_idx <= 18` (cortical types), and IT = idx 1-5 (L2_3_IT, L4_5_IT, L5_IT, L6_IT, Car3).
- **Only 836 of 1,448 cohort neurons have a usable transcriptomic label (`tx_hq`).** 494 have subclass `NA` (`subclass_joint` doesn't recover them). Another 118 carry non-cortical labels (MB, TH, HY, CA, ENT, …), and all of them are `tx_hq=False`. Filtering on `tx_hq` removes both groups.
- **Labelled cohort composition** (all qc-pass, before the `tx_hq` filter): L6_CT 253, L5_IT 129, L4_5_IT 109, L5_ET 92, L6_IT 80, gaba_Ctx_MGE 60, PG 56, L2_3_IT 46, L6b 29, NP 12, plus the non-cortical tail above.
- **Cohort indexing gotcha.** `cells.in_cohort`/`cohort_row` index the unfiltered cohort (1,512 rows in `proj_neurons_cohort.mat`). Apply `pn.nm1_qc_pass` to get the 1,448.
- **Dead fields.** `cc_cells_all_canon/angle` (constant 180) and `depth` (all 0) are placeholders. Use `soma_depth` (normalized cortical depth 0-200, NaN outside cortex) instead.
- **Projection profiles look as expected.** L6_CT → LGd / LAT / ATN (thalamus); L5_ET → SCs / SCm; IT types → VISl / VISpl / VISpor / RSP. The NA block mixes CT-like and IT-like patterns, so projection alone could partly impute type. Rolonies per neuron: median 22, IQR 13-41, max 268.
- **Area names need cleaning.** Parent areas include `NA` (3,007 rolonies, unannotated), fiber tracts (`lfbst`, `cc`, `mfbc`) and local VISp, the top "target" by count. The README's 18 analysis targets are a curated subset: VIS areas, RSP, SSp-bfd, LGd, LP, LD, RT and SC.
- **CCF coordinates are in voxel units, apparently 25 µm.** Cohort somas span x ≈ 310-410, y ≈ 20-85, z ≈ 90-160.

## Next-step candidates

1. Export a tidy cohort table plus the projection matrix restricted to the 18 targets (an AnnData or parquet) so later scripts don't touch `.mat` files.
2. Decide how to handle the 494 `NA` neurons: drop them, or map them using the `xck_abc_mapping` Harmony/KNN labels.
3. Pull the curated 18-target definition from `lib/xcq08_load_canon_target_groups.m` / `xcf21_load_target_groups.m`.
