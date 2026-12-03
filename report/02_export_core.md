# 02. Core export of the Majeed et al. 2026 data (2026-12-03)

Script: `scripts/02_export_core.py` (about 3 min). Output: `local_data/res/02_export_core/` (`barseq.paths.CORE_DIR`), 695 MB in total. The original Synapse download (`scripts.zip` + `extracted/`, 41 GB) was deleted afterwards. To rerun scripts 00 or 02, re-download `syn77214049` and unzip it to `local_data/raw/majeed2026_barseq2/extracted/`.

## Files

| File | Size | Contents |
|---|---:|---|
| `cohort.h5ad` | 0.5 MB | 1,512 projection neurons × 109 genes (counts, float32). Rows = the stored cohort (criteria 1-4) |
| `cohort_rolonies.csv.gz` | 2 MB | 47,810 matched axonal rolonies: `uid, ccf_ap, ccf_dv, ccf_lr, sl_x, sl_y, sl_z, slice, parent, name, is_nonvisp` |
| `cells.h5ad` | 608 MB | All 6,866,714 segmented cells × 109 genes, light obs |
| `pseudotime_it.csv.gz` | 37 MB | Authors' IT table (140,457 × 44): pseudotime, UMAP, 20 PCs, CCF, layer |
| `ref/` | 13 MB | CCFv3 `structure_tree_safe_2017.csv`, `annotation_25_2017.nrrd`, ontology json, flatmap files, layer depths |
| `abc_mapping/` | 36 MB | `xck12`/`xck17` Harmony ABC-atlas predictions, ABC cluster annotation table |
| `source_docs/` | — | Package README, SEED/EXTERNAL_DATA.md, LICENSE-DATA, CITATION.cff, Synapse manifest |

### `cohort.h5ad`
- **obs (index `uid`):**
  - identity and position: `brain`, `cell_row` (1-based row in `cells.h5ad`), `slice`, `ccf_ap/dv/lr`, `sl_x/y/z`, `soma_depth`;
  - labels: `subclass`, `clust` (categorical, `NA` = unassigned) and `subclass_idx`, `clust_idx`;
  - QC flags: `tx_hq`, `verified_isbc`, **`nm1_qc_pass`** (→ the paper's 1,448);
  - QC metrics: `n_rolonies`, `nonvisp_count`, `nslice_nonvisp`, `maxfrac_nonvisp`, `nm1_*`;
  - contralateral metrics (`n_contra*`, `frac_contra`, `contra_medial_*`, `max_ml_past_midline_um`);
  - projection summaries: `proj_has_it/et/ctproj`, `proj_inj_idx`, `proj_lat_score/entropy` (0 = not computed).
- **obsm:** `proj_area` (1,512 × 429 fine areas) and `proj_parent` (1,512 × 126 parent areas), rolony counts. Column names are in `uns['proj_area_names']` / `uns['proj_parent_names']`. Columns include non-targets (`VISp`, `NA`, fiber tracts), so filter before analysis.
- **uns:** `subclass_names`, `clust_names`, `qc` (`MIN_NONVISP=5`, `MIN_SLICES=2`, `MAX_SLICE_FRAC`, `excluded_parents`, `nm1_rule`), `source`.

### `cells.h5ad`
- **obs (index `uid`):**
  - `brain` (`777552`/`824690`), `brain_batch` (824690 split into two imaging batches);
  - `slice`, `ccf_ap/dv/lr`, `sl_x/y/z`, `soma_depth`, `ccf_ano`, `region` (fine, layer-level), `region_parent`;
  - `subclass`, `clust`;
  - `tx_hq`, `is_barcoded`, `verified_isbc`, `in_cohort`, `cohort_row` (1-based row in `cohort.h5ad`, nullable).
- **var:** gene with its `codebook` sequence. The 5 `unused-*` codebook slots are dropped (644,088 counts in total).

**Dropped on purpose:** imaging bookkeeping, soma barcode calls, the joint taxonomy, the empty `angle`/`depth` fields, the rolony/linkage tables and the paper-panel-only reference data. See `note/majeed2026_data_tables.md`.

## Verification (all against the source `.mat` files before deletion)

- **Cohort.** 1,512 unique uids. `nm1_qc_pass` = 1,448 (777552: 1,035), and `& tx_hq` = 836. X equals source `expmat` (109 genes) exactly; projection-matrix totals equal the source.
- **Rolony tables.** Rows per neuron equal `n_rolonies` for every neuron. `is_nonvisp` rows equal `nonvisp_count` for every neuron. `proj_parent` row sums equal `n_rolonies` for every neuron.
- **Paper criteria.** All 1,448 qc-pass neurons satisfy ≥5 non-VISp rolonies, ≥2 sections and max-section fraction ≤0.8.
- **Cells.** Shape 6,866,714 × 109. X total and nnz equal the source (minus the unused genes). Flags: in_cohort 1,512, is_barcoded 12,293, verified 10,616. Subclass, VISp (341,078) and per-brain counts match report 00.
- **Cross-links.** `cohort.cell_row` → cells uid and `cells.cohort_row` → cohort uid both round-trip. Cohort expression and CCF equal the cells rows for the same uid.
- **Label rule.** `tx_hq` ⟺ `1 <= subclass_idx <= 18` holds for every cell. (`NA` implies not `tx_hq`, but not the other way round: 118 cohort neurons have non-cortical labels and `tx_hq=False`.)
- **Coordinates.** CCF columns are `[ap, dv, lr]` in 25 µm voxels. 272 cells have `ccf_dv` ≥ 320 (below the atlas volume); all are unannotated (`ccf_ano = 0`, region `NA`).
