# Majeed et al. 2026 axonal BARseq2: data tables (Synapse syn77214049)

Original location: `local_data/raw/majeed2026_barseq2/extracted/data/` (**deleted after export**; analysis-ready files are in `local_data/res/02_export_core/`, see `report/02_export_core.md`). Each data folder stores one variable per `.mat` file (variable name `val`); row *i* of every file in a folder is the same entity. Read with `barseq.io.load_var`. "Likely" marks fields inferred from their values rather than documented. See also `report/00_dataset_exploration.md`.

## Why the cell counts shrink: 6.87 M → ~10 k → 1,512 → 1,448

| Stage | n | What it is |
|---|---:|---|
| Segmented cells | 6,866,714 | Every cell segmented in the in situ gene imaging, across all 112 sections of both brains, brain-wide. The barcodes were delivered by viral injection into VISp, so almost none of these cells can carry a barcode |
| `is_barcoded` | 12,293 | A barcode was called at the soma |
| `verified_isbc` | 10,616 | Soma barcode manually verified |
| `in_cohort` (stored, criteria 1-4) | 1,512 | Also VISp soma plus enough axonal signal (below) |
| `nm1_qc_pass` (criterion 5) = **paper cohort** | **1,448** | 777552: 1,035; 824690: 413 |
| `& tx_hq` | 836 | Also has a cortical transcriptomic label (`subclass_idx` 1-18) |

**Paper's criteria** (main text: "We focused on 1,448 neurons whose somata were localized to VISp, and had sufficient barcodes detected in the axons (≥5 rolonies outside of VISp)"; full list in Methods). A neuron needs:
1. a manually verified soma barcode;
2. its cell body in VISp;
3. ≥5 matched axonal barcode rolonies in target areas outside VISp;
4. those rolonies spread over ≥2 sections, with ≤80% on any one section;
5. to pass the barcode-mismatch quality filter.

**How the criteria map onto the data** (consistent with the stored fields; not re-derived rigorously):
- **Criterion 1 is the 12 k → 10.6 k step.** `is_barcoded` → `verified_isbc`.
- **Criteria 2-4 are the ~10.6 k → 1,512 step.** They match `meta.MIN_NONVISP = 5`, `meta.MIN_SLICES = 2`, `meta.MAX_SLICE_FRAC` and `meta.excluded_parents = {VISp, NA, root}`. That last field means rolonies in VISp, or with no or only root annotation, don't count as targets. All 1,512 stored cohort somata are in VISp. This is the biggest drop: most verified barcoded somata have too few matched axonal rolonies. The likely reasons:
  - axons are sparsely sampled in thin sections;
  - only uniquely matched rolonies count (linkage `unique_mat_nodendrite_compfilt` has about 81 k links);
  - part of the brain wasn't imaged (the right hemisphere is covered only near the midline);
  - some barcoded cells lie outside VISp.
- **Criterion 5 is the 1,512 → 1,448 step.** `meta.nm1_qc.rule`: `nm1_uniq_ratio >= 0.40 → fail`, where the ratio is (number of distinct one-mismatch barcodes) / (total matched rolonies). 64 neurons fail; their matches scatter over many near-miss sequences, which suggests they picked up other neurons' axons.
- **`proj_neurons_cohort.mat` stores all 1,512.** Filter with `pn.nm1_qc_pass` to get the paper's 1,448. `cells.in_cohort`/`cohort_row` index the 1,512.

## 1. `cc_cells_all_canon/`: every segmented cell (6,866,714 rows, both brains)

**Identity and location**

| File | Shape | Meaning |
|---|---|---|
| `uid` | strings | Unique cell id `brain_batch_slice_id`, e.g. `777552_1_33_141127`. This is the join key everywhere |
| `id` | uint32 | Cell id within its section |
| `brain_name` | strings | `777552`, `824690_20251015`, `824690_20251106` (brain 2 was imaged in two batches) |
| `batch_num`, `slice`, `fov` | ints | Imaging batch (1-8), coronal section (1-127), field of view (1-1362) |
| `fov_names` | struct | Per batch, the FOV index → tile name, e.g. `MAX_Pos1_000_003` |
| `pos` | N×2 | Position in the stitched section image, in pixels |
| `pos40x` | N×2 | Position within the field of view at 40x (0-3200 px) |
| `CCF` | N×3 | Allen atlas (CCFv3) coordinate in 25 µm voxels (midline ML = 228) |
| `CCF_streamlines` | N×3 | Cortical streamline coordinates: two flatmap axes plus depth along the cortical column |
| `soma_depth` | N | Normalized cortical depth from 0 (pia) to 200 (white matter); NaN outside cortex |
| `CCFano`, `CCFname`, `CCFparentname` | N | Atlas region: numeric id, fine name (e.g. `VISp2/3`), parent name (`VISp`) |
| `angle`, `depth` | N | **Empty**: constant 180 and all zeros |
| `src_row` | N | Row in the authors' original cell table before de-duplication |

**Gene expression**

| File | Shape | Meaning |
|---|---|---|
| `expmat` | sparse 6.87M×114 | Integer counts: rows are cells, columns are genes |
| `genes` | 114×2 | Gene name and its 7-nt codebook sequence. 109 real genes + `unused-1..5` |
| `tx_hq` | bool | Transcriptome passed QC. Exactly equivalent to "subclass is one of the 18 cortical types" |

**Cell-type labels.** Plain fields are the authors' inferred taxonomy; `_joint` fields are a reference joint clustering.

| File | Meaning |
|---|---|
| `subclass`, `clust` | Label strings per cell (`NA` if unassigned) |
| `subclass_idx`, `clust_idx` | Integer codes: 0 = NA, otherwise a 1-based index into the names lists. Order is curated: idx 1-18 are cortical types, and 1-5 are the IT types (L2/3, L4/5, L5, L6 IT, Car3) |
| `subclass_names` (46), `clust_names` (185) | Lookup tables for the codes |
| `*_joint` versions of all of the above | Same layout for the joint taxonomy |

**Soma barcodes.** Each projection neuron carries a 15-nt RNA barcode. Bases are coded 1-4; 5 in the `_hd` version means no call.

| File | Meaning |
|---|---|
| `is_barcoded` | A barcode was called at this soma (12,293 cells) |
| `verified_isbc` | The barcode was manually verified (10,616 cells) |
| `soma_bc` | N×15: barcode called at the soma |
| `soma_bc_hd` | N×15: a second barcode call made by a different method, used in preference when available (base 5 = no call) |
| `soma_bc_score` | N×15: per-base confidence (0.5-1) |
| `soma_bc_sig`, `soma_bc_sig_hd` | N×4×15: raw signal per sequencing channel (4) per cycle (15) behind each call |
| `dom_bc`, `dom_bc_count` | The dominant barcode at the soma and how many reads support it |
| `all_bc`, `all_bc_count` | All barcodes detected at the soma (a list per cell) and their counts |
| `in_cohort`, `cohort_row` | Whether the cell is in the stored 1,512 cohort, and its row there |

## 2. `cc_bc_combined_canon/`: every axonal barcode rolony (23,270,635 rows)

Brain 777552 comes first (15.95 M rows; `n_bc_777552` stores that split point), then 824690.

| File | Meaning |
|---|---|
| `seq` | 23.3M×15: the barcode sequence, bases coded 1-4. This is what gets matched to `soma_bc` |
| `bcid` | Barcode id. Likely groups identical sequences |
| `uid` | Rolony id (`bc7_1_1`, …) |
| `brain`, `batch_num`, `slice`, `fov`, `pos`, `pos40x` | Same meanings as for cells |
| `CCF`, `CCF_streamlines`, `CCFano` | Atlas location of the rolony |
| `CCFname`, `CCFparentname` | Region names. About 10 GB each and very slow to load; map `CCFano` to names through the ontology instead |
| `int` | 15 per-cycle intensities |
| `qual` | 15 per-cycle base-call qualities |
| `sig` | 60 values per rolony (likely 4 channels × 15 cycles), stored transposed |

## 3. `cc_rolonies_all_canon/`

| File | Meaning |
|---|---|
| `is_matched` | Whether this rolony was matched to a soma |
| `matched_neuron_uid` | The `uid` of the cell it was matched to |

## 4. `conn_dedup.mat`: cell × rolony linkage

It contains `conn.neuron_uid` and `conn.bc_uid` (row and column ids) plus sparse 6.87M × 23.3M matrices at successive filtering stages. The meanings after `unique_mat` are inferred from the field names.

| Matrix | Links | Meaning |
|---|---:|---|
| `mat` | 12.6 M | All raw barcode matches |
| `barseq_mat` / `_fovfiltered` | 10.7 M | After matching QC / after removing bad fields of view |
| `unique_mat` (= `unique_mat_strict`) | 160 k | Only rolonies whose barcode matches a single soma |
| `unique_mat_strict_dbscan` | 136 k | After spatial clustering cleanup |
| `unique_mat_nodendrite` | 86 k | After removing rolonies near the soma, i.e. dendrites and local signal |
| `unique_mat_nodendrite_compfilt` | 81 k | Plus a sequence-complexity filter. **This is the version the paper's scripts use** |

## 5. `proj_neurons_cohort.mat`: the analysis-ready projection cohort

The most useful file. It has two structs.

`pn` covers 1,512 neurons; filter with `nm1_qc_pass` to get the paper's 1,448.

| Field group | Contents |
|---|---|
| Identity | `uid`, `brain`, `cell_row` (row in the cells table), `src_row` |
| Location | `CCF`, `CCF_streamlines`, `soma_depth`, `slice`, `pos` |
| Barcode | `soma_bc`, `verified_isbc` |
| Expression and labels | `expmat` (1,512×114), `genes`, `tx_hq`, plus the label fields above with their name lookups (the full 46/185 lists) |
| Projection matrices | `proj_mat` (neuron × 429 fine areas, in `proj_area_names`) and `proj_matparent` (× 126 parent areas, in `proj_parent_names`), both rolony counts |
| Projection summaries | `proj_has_itproj/etproj/ctproj`, `proj_lat_score/entropy`, `proj_inj_idx` |
| Raw rolonies | `rolonies`: a per-neuron table of its matched rolonies (CCF, region, …) |
| QC metrics | `n_rolonies`, `nonvisp_count`, `nslice_nonvisp`, `maxfrac_nonvisp` (criteria 3-4). Then `nm1_n_total/n_h1/n_uniq`, `nm1_frac`, `nm1_uniq_ratio`, `nm1_qc_pass` (criterion 5) |
| Contralateral | `n_contra*`, `frac_contra`, `contra_medial_*`, `max_ml_past_midline_um`. Only the medial contralateral side was imaged, so contralateral VISp/HVA projections are undetectable |

`meta` holds the QC thresholds (`MIN_NONVISP`, `MIN_SLICES`, `MAX_SLICE_FRAC`, `excluded_parents`), the `nm1_qc` and `contra_medial` rules as text, counts, source files and dates.

## 6. Smaller inputs

| Path | Contents |
|---|---|
| `xco04_pseudotime/pseudotime_joined.mat` | A table of 140,457 IT cells × 44 columns: uid, subclass, CCF, depth, layer, `pseudotime`, UMAP, 20 PCs |
| `retinotopy_registration/*.npy` | Warped azimuth/altitude visual-field maps from an early registration, used in one robustness check only |
| `isi_degree_calibration.mat` | Converts flatmap units to degrees of visual angle |
| `frozen/` | The cached Allen Connectivity API query behind Fig 1g, and saved permutation-null draws behind Fig 4e |

## 7. Third-party reference data (cite the original sources)

| Path | Contents |
|---|---|
| `ref/` | Allen CCFv3 atlas (annotation volume, ontology, flatmap and streamline files), Sorensen et al. single-neuron reconstructions (`.mat` + SWC geometry), the ABC atlas cluster table |
| `ref_local/` | Allen visual-cortex retinotopy maps per specimen, cortical view lookups, comparison datasets (axonal BARseq A1, MAPseq A1, Synapse-seq V1), Sorensen soma depths |
| `xck_abc_mapping/` | R `SingleCellExperiment` objects (`.rds`) for mapping onto the Allen ABC atlas, plus two Harmony prediction tables (`.csv.gz`). A possible way to label the 494 `NA` cohort neurons |
| `xct_abc_merfish_638850/` | One ABC MERFISH section: cell metadata, CCF coordinates, region acronyms. Used as a layer-distribution reference |

## What downstream analysis needs vs. what is redundant

The per-neuron rolony tables in `pn.rolonies` (columns `ccf_ap, ccf_dv, ccf_lr, sl_x, sl_y, sl_z, slice, parent, name, is_nonvisp`; 47,810 rolonies for the 1,512 neurons) already hold every matched axonal rolony. Re-binning projections therefore doesn't need the 23 M-row rolony table.

**Keep:**

| Priority | Files | Why |
|---|---|---|
| Core | `proj_neurons_cohort.mat` | Self-contained: expression, labels, soma position, projection matrices, per-neuron rolony tables, QC flags |
| Context | About 15 of the 47 files in `cc_cells_all_canon/`: `uid`, `brain_name`, `slice`, `CCF`, `CCFano`, `CCF_streamlines`, `soma_depth`, `expmat`, `genes`, `subclass_idx`/`clust_idx` + `_names`, `tx_hq`, `is_barcoded`, `verified_isbc`, `in_cohort` | The background population (6.87 M cells) as a transcriptomic and spatial reference |
| Lookup | `ref/ccf_files/structure_tree_safe_2017.csv`, `annotation_25_2017.nrrd`, flatmap files | Region hierarchy and plotting |
| Optional | `xco04_pseudotime/`, `xck_abc_mapping/*harmony_predictions.csv.gz` | Authors' IT pseudotime; ABC-atlas label predictions (could label the 494 `NA` neurons) |

**Redundant, or internal processing only:**

| Files | Why |
|---|---|
| `cc_rolonies_all_canon/` (section 3), `conn_dedup.mat` (section 4) | Soma-to-axon matching and its QC stages. Needed only to redo matching or to widen the cohort beyond 1,512 |
| `cc_bc_combined_canon/` (section 2, 23 GB) | Sequencing-level data (`seq`, `int`, `qual`, `sig`, `bcid`, `fov`, `pos`). Possible use: a brain-wide rolony-density baseline |
| `soma_bc*`, `dom_bc*`, `all_bc*` | Used only for matching |
| `pos`, `pos40x`, `fov`, `fov_names`, `batch_num`, `src_row`, `id` | Image-processing bookkeeping |
| `CCFname`, `CCFparentname` | Can be derived from `CCFano` + the structure tree |
| `angle`, `depth` | Empty placeholders |
| `*_joint` labels | Reference taxonomy; we use the inferred one |
| `retinotopy_registration/`, `isi_degree_calibration.mat`, `frozen/`, `ref/sorensen_files`, most of `ref_local/`, `xct_abc_merfish_638850/` | Reproduce specific paper panels only |

**Status (2026-12-03):** the "keep" set is exported to `local_data/res/02_export_core/` by `scripts/02_export_core.py` (see `report/02_export_core.md`). The original download (`scripts.zip` + `extracted/`) was then deleted; re-download from Synapse to rerun scripts 00 and 02.

## Practical takeaways

- For expression-to-projection work, start from `proj_neurons_cohort.mat`. Apply `nm1_qc_pass` (1,448 neurons), then `tx_hq` (836 with a usable cell type).
- Reach for the raw cell and rolony tables only if you want to redo the matching or binning.
- Use `conn_dedup.unique_mat_nodendrite_compfilt` as the linkage matrix, the same one the paper uses.
