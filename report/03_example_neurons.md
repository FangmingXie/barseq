# 03. Example neurons: soma → axonal rolonies (2026-12-03)

Plan: `plan/03_projection_visuals.md`, part 1. Script: `scripts/03_example_neurons.py` (about 30 s). Shared code: `src/barseq/projection.py`, `src/barseq/plotting.py`.
Outputs: `local_data/fig/03_example_neurons/{subclass}_{uid}.png|pdf`, `overview.png|pdf`, and `local_data/res/03_example_neurons/examples.csv`.

## What the figures show
- **Selection:** the top 2 neurons by non-VISp rolony count for each of L2_3_IT, L4_5_IT, L5_IT, L6_IT, L5_ET, L6_CT, from qc-pass & `tx_hq` neurons. 11 of the 12 come from brain 777552.
- **Per-neuron panels:**
  1. dorsal (LR × AP), sagittal (AP × DV) and coronal (LR × DV) CCF views, with outlines of the brain (grey), thalamus (dotted) and VISp (dashed). Lines run from the soma (star) to each rolony, coloured by target group.
  2. a cortical flatmap of the cortical rolonies, with area borders and names;
  3. rolonies per target: the 18 targets, then the top 5 named non-target areas, then the rest.
- **Title:** the transcriptomic type, plus the authors' projection class (`IT only` / `ET` / `CT`, from `proj_has_*proj`).

## Checks behind the plotting code
- **Target matrix.** `target_matrix` (18 targets) equals a recount from `cohort_rolonies.csv.gz` for every neuron. 73% of non-VISp rolonies in qc-pass neurons fall in the 18 targets.
- **Atlas axes.** The annotation volume is indexed `[ap, dv, lr]`: all 1,448 qc-pass somata look up to VISp layers 1-6b.
- **Flatmap orientation.**
  - The label image (`flatmap_butterfly.nrrd`) is indexed `[sl_x, sl_y]`: 1,306 of 1,319 somata fall in one label (VISp).
  - `flatmap_borders.mat` is stored transposed: transposed, 100% of border pixels lie within 3 px of a label edge; untransposed, 11%.
- **Flatmap names.** Area names are derived from data: the dominant rolony atlas parent within each flatmap label. 21 areas are named with 86-100% purity, which also confirms the alignment.
- **Rolonies outside the flatmap image.** 65 rolonies have `sl_x` > 1360, outside the image (probably the other hemisphere in the butterfly layout). They're not drawn on the flatmap.

## Observations
- **Type-typical patterns are visible.**
  - IT neurons project to higher visual areas and RSP, e.g. L4_5_IT `777552_1_33_230750`: VISpl, VISl, RSPd/agl/v.
  - The L5 ET neuron `777552_3_77_4141303` sends most rolonies outside the 18 targets, ventrally, toward the brainstem, plus to LP/LD and SC.
  - L6 CT neurons project to the visual thalamus.
- **The "most rolonies" rule over-selects neurons whose projection class disagrees with their type: 4 of 12.**
  - `777552_1_41_2621279`: L2_3_IT, CT-like, depth 150/200. The depth is implausible for L2/3.
  - `777552_1_41_2621243`: L6_IT, CT-like, a neighbour of the previous neuron (99 µm away, same section).
  - `777552_1_41_2630601`: L5_IT, ET-like (SC, LP, RT, brainstem).
  - `777552_4_81_350671`: L5_ET, CT-like.

  These are not double-assigned rolonies: the two neighbours share no rolonies, and only 1 rolony in the whole cohort is assigned to two neurons. The most likely explanation is transcriptomic label errors. Kept as is by decision; the titles show the discordance.
- **Population-wide, type and projection class mostly agree** (qc-pass & `tx_hq`, main types):

  | subclass | IT only | ET | CT | none/mixed |
  |---|---:|---:|---:|---:|
  | L2_3_IT | 40 | 0 | 1 | 5 |
  | L4_5_IT | 79 | 0 | 4 | 26 |
  | L5_IT | 89 | 3 | 9 | 28 |
  | L6_IT | 55 | 3 | 9 | 13 |
  | L5_ET | 17 | 56 | 9 | 10 |
  | L6_CT | 62 | 3 | 159 | 29 |

  The fraction of subcortical rolonies (LGd/LP/LD/RT/SC) has a median of 0 for IT types, 0.40 for L5_ET and 0.57 for L6_CT. Notably, 62 L6_CT neurons are IT-only, perhaps because their thalamic axons were missed in sparse sampling, or because of label errors.

## Implications for part 2
- Type labels are imperfect. The within-type models (2c) should be run two ways: by transcriptomic type, and by projection class.
- A sensitivity analysis should drop type-discordant neurons.
