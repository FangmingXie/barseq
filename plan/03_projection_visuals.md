# Plan: projection visuals: example neurons and location → projection (2026-12-03)

Input: the core export only (`barseq.paths.CORE_DIR`): `cohort.h5ad`, `cohort_rolonies.csv.gz`, `ref/`. Static figures (matplotlib, PNG + PDF).

## Facts this plan relies on (checked in the data)
- **Soma position:**
  - CCF `ccf_ap/dv/lr`: 25 µm voxels. All somata are in the left hemisphere (LR < 228 = midline).
  - Cortical-sheet position `sl_x`, `sl_y` (flatmap): available for 1,319 of the 1,448 qc-pass neurons.
  - Depth `sl_z` ≡ `soma_depth`: 0 = pia, 200 = white matter.
- **Rolony position:** CCF for every rolony. `sl_x/sl_y/sl_z` only for cortical rolonies; 58% (the subcortical ones) are NaN.
- **The paper's 18 targets:** VISpor, VISpl, VISli, VISl, VISal, VISrl, VISa, VISam, VISpm, RSPagl, RSPd, RSPv, SSp-bfd, LGd, LP, LD, RT, SC.
  - 14 are columns of `obsm['proj_parent']`.
  - LP, LD and RT are only fine areas (`obsm['proj_area']`).
  - SC = `SCs` + `SCm` (parent).
- **Cohort and types:** qc-pass = `obs.nm1_qc_pass` (1,448); typed = `& tx_hq` (836). Main excitatory types: L6_CT 253, L5_IT 129, L4_5_IT 109, L5_ET 92, L6_IT 80, L2_3_IT 46. There are also 60 `gaba_Ctx_MGE` with projections; they're excluded from type-stratified analyses and flagged as a curiosity.
- **Sparse sampling:** median 22 rolonies per neuron (IQR 13-41). Depth is strongly confounded with type.

## Shared code (`src/barseq/`)
- **`projection.py`:**
  - `target_matrix(adata) -> DataFrame` (neurons × 18 rolony counts) built from the parent and fine columns above;
  - `binary` (≥1 rolony) and `fraction` (count / `nonvisp_count`) helpers;
  - the canonical target order plus groups: visual HVAs / RSP / SSp / visual thalamus (LGd, LP, LD) / RT / SC.
- **`plotting.py`:**
  - brain outline per view (dorsal AP×LR, sagittal AP×DV, coronal LR×DV) from max-projections of `ref/annotation_25_2017.nrrd`, plus optional outlines of the target areas;
  - cortical flatmap area borders from `ref/flatmap_borders.mat`.
  - The `.nrrd` file needs either a ~15-line reader (header + gzip raw) in `io.py`, which is preferred because it adds no package, or `pynrrd`.

**Sanity checks before any figures:**
- the target-matrix row sums are ≤ `nonvisp_count`;
- cohort somata drawn on the flatmap borders land in VISp;
- the outline orientation is correct (VISp posterior-dorsal);
- coordinates agree across the two brains.

## Part 1: example neurons (`scripts/03_example_neurons.py`)
- **Selection:**
  - pool: qc-pass & `tx_hq`;
  - for each of L2_3_IT, L4_5_IT, L5_IT, L6_IT, L5_ET, L6_CT, take the top 2 by `nonvisp_count` (12 neurons);
  - the uids are written to `res/03_example_neurons/examples.csv` so the selection can be swapped by hand.
- **Per-neuron figure** (one row of panels):
  1. dorsal view (AP × LR) with brain outline;
  2. sagittal view (AP × DV);
  3. coronal view (LR × DV);
  4. cortical flatmap (cortical rolonies only) with area borders;
  5. a bar chart of rolonies per target (18 + "other non-VISp").

  In panels 1-3, thin lines run from the soma (star) to each rolony, and rolonies are coloured by target group (VISp and local rolonies in light grey).
- **Overview figure:** all 12 examples on the dorsal and sagittal views, coloured by subclass, to contrast type-typical patterns: IT → cortex, ET → SC/thalamus, CT → LGd/LP.
- **Outputs:** `fig/03_example_neurons/{uid}.png|pdf`, `overview.png|pdf`.

## Part 2: projection vs. soma location (`scripts/04_projection_vs_location.py`)
**Population:** qc-pass neurons (1,448). The flatmap analyses use the 1,319 with `sl_x/sl_y`. Type-stratified analyses use the six excitatory types above (`tx_hq`).

**Measures** per neuron × target:
- main: `P` = projects (≥1 rolony);
- supplement: `F` = target rolonies / `nonvisp_count`.

**2a. Sheet maps**
- 18 small multiples on the flatmap (soma `sl_x`, `sl_y`): all somata in light grey, projecting neurons coloured.
- A matching set of smoothed P(project) fields: Gaussian-kernel ratio, with the bandwidth chosen from soma spacing and low-density areas masked.
- Same maps with `F` as the supplement.

**2b. Depth profiles**
- P(project | depth bin) per target, in 10 bins of 20 units, with binomial (Wilson) CIs.
- A heatmap of targets × depth.
- `F` version as the supplement.

**2c. Within-type control**
- **Faceted profiles:** the depth and sheet profiles from 2a-2b, faceted by subclass. Show only bins with ≥10 neurons.
- **Model:** a logistic regression per target, `P ~ x + y + depth + C(subclass) + C(brain) + log(nonvisp_count)`, on standardized coordinates.
  - The `log(nonvisp_count)` term absorbs detection depth, since richer neurons hit more targets.
  - Fit only targets with ≥30 positive neurons.
  - Report coefficients for x, y and depth with 95% CIs as a forest plot or heatmap, side by side with the same model without `subclass`. This shows how much of the "location" effect is really cell-type composition.
  - Use BH-FDR across targets × coordinates.
- **Sensitivity:** restrict to neurons with `nonvisp_count` ≥ 15.

**2d. Target topography: does soma position predict where axons land?**
- **Cortical targets (HVAs, RSP, SSp-bfd):**
  - per neuron × target with ≥2 rolonies there: the centroid of those rolonies on the flatmap;
  - scatter soma `sl_x` vs centroid `sl_x` (and the same for `y`), one panel per target, coloured by brain;
  - Spearman ρ with a shuffle null that permutes somata within brain.
- **Thalamic and SC targets (LGd, LP, SC):** the same, using the rolony CCF centroid (AP/LR/DV) instead of flatmap coordinates.
- **Expectation:** retinotopic-like ordering, e.g. VISp → LGd and VISp → SC topography as positive controls.

**Outputs:**
- figures: `fig/04_projection_vs_location/`;
- tables in `res/04_projection_vs_location/`: target matrix, per-bin probabilities, model coefficients, topography ρ.

## Caveats to state in the report
- **Detection is sparse and AP-sampled.** Sections are discrete, so targets falling between sections are under-detected, and binary P depends on a neuron's total rolonies (handled by the covariate and the sensitivity analysis).
- **The contralateral side is barely imaged.** Contralateral VISp and higher visual area projections are undetectable.
- **Results should hold in each brain separately.** 777552 has 1,035 neurons and 824690 has 413, so check per-brain consistency for the main effects.
- **Depth and subclass are entangled.** That's why 2c is the key panel for interpreting 2b.

## Possible new dependency (ask first)
- `statsmodels` (conda), for logistic regression with CIs.
- Fallback without it: scipy-based fitting with bootstrap CIs.

## Deliverables
`scripts/03_example_neurons.py`, `scripts/04_projection_vs_location.py`, `src/barseq/{projection,plotting}.py`, `report/03_example_neurons.md`, `report/04_projection_vs_location.md`.
