# 04. Projection vs. soma location (sheet x/y, depth) (2026-12-03)

Plan: `plan/03_projection_visuals.md`, part 2. Script: `scripts/04_projection_vs_location.py` (about 2.5 min).
Outputs: `local_data/fig/04_projection_vs_location/` (2a-2d, PNG + PDF) and `local_data/res/04_projection_vs_location/` (target counts, coverage, depth tables, model coefficients, topography).

## Setup
- **Neurons:** qc-pass (1,448). 1,319 have flatmap coordinates; 1,437 have a depth.
- **Coordinates** (checked on somata):
  - sheet x = `sl_x`, tracks CCF LR (ρ = 0.93), **lateral → medial**;
  - sheet y = `sl_y`, tracks CCF AP (ρ = 0.79), **anterior → posterior**;
  - depth = `soma_depth`, 0 = pia, 200 = white matter.
- **Measures:** P = projects (≥1 rolony in the target). F = target rolonies / non-VISp rolonies.

## Coverage control (found during this analysis, and essential)
The two brains image different AP ranges. Section AP (25 µm voxels) spans 268-405 in 777552 but only 317-409 in 824690. Brain 824690 shows **0%** projection to LGd, LP, LD, RT, VISa and SSp-bfd, versus about 30% in 777552. That's missing data, not biology.

Without a correction, this creates spurious location effects, because 824690 neurons make up 41% of the lateral soma cluster but only 16% of the medial one.

**Fix:**
- For each target, compute the fraction of its left-hemisphere volume lying within 100 µm (AP) of an imaged section, per brain (`target_coverage_by_brain.csv`).
- Use only brains with ≥80% coverage.
  - Both brains: VISpor, VISpl, VISli, VISl, VISal, VISpm, SC.
  - **777552 only:** VISrl, VISa, VISam, RSPagl/d/v, LGd, LP.
  - **Partial** (777552 is the best but < 80%): SSp-bfd 0.57, LD 0.49, RT 0.34.
- Figure labels show `[brains]` and "partial".

## Results

### 2a / 2c-model. Sheet position: projections favour neighbouring areas
The logistic models below are fit on main types, qc & `tx_hq`, on the flatmap and in covering brains. Coefficients are log-odds per SD; FDR < 0.05 unless noted.
- **Lateral somata project more to lateral HVAs:**
  - VISl β = −0.89, VISpor −0.61, VISpl −0.54 (sheet x, with type).
- **Medial somata project more to medial areas:**
  - VISpm +1.05, VISa +1.19, VISam +0.66, RSPagl +0.53.
- **Anterior somata project more to anterior areas:**
  - VISrl −1.58, SSp-bfd −1.44, VISa −1.04, VISal −0.78, VISam −0.62 (sheet y).
- **Posterior somata project more to VISpl:** +0.47.
- **Robustness:** these hold with and without cell type, in type-concordant neurons, and (mostly) in neurons with ≥15 non-VISp rolonies.

So sheet position is not explained by cell type: each VISp neuron favours the higher visual areas adjacent to it on the cortical sheet.

### 2b / 2c. Depth: superficial → cortical, deep → thalamic; partly but not fully cell type
- **All neurons:**
  - P(VISl) falls from about 0.8 near the pia to about 0.25 at the white matter; VISal, VISrl and SSp-bfd are also superficial-biased.
  - LGd, LP, LD and RT are near 0 above depth about 140 and 0.4-0.7 below.
  - SC peaks at mid-depth (≈ 90-130, L5).
- **Depth coefficients with type in the model:**
  - **Deep:** LGd +0.82 (vs +1.48 without type), LP +1.68, LD +2.65 (partial coverage), RT +0.85 (partial).
  - **Superficial:** VISl −0.67, VISal −1.09, VISrl −1.06, SSp-bfd −1.25, VISli −0.56.
  - So the depth effect shrinks for LGd once type is included but remains, and it persists for the cortical targets.
- **Within type (`2c_depth_by_type`):**
  - L6_CT: deeper → more LGd/LD (P up to about 0.7 at depth 170-190);
  - L5_ET: SC at about 0.5-0.6 across its depths;
  - L4_5_IT: deeper → more VISpl;
  - L5_IT: mid-depth → more RSP.

  Each type covers a narrow depth range, so within-type depth effects are estimated over small ranges.
- **Concordant-only model** (cortical targets only; for subcortical targets it would be circular, since concordant IT neurons have no subcortical projections by definition):
  - depth turns positive for RSPagl (+0.98), RSPd (+0.99) and VISpl (+0.85);
  - so within concordant IT neurons, deeper cells favour RSP and VISpl.

### 2d. Topography: soma position predicts where axons land
The test is Spearman ρ between soma flatmap position and the centroid of the neuron's rolonies in each target, with a shuffle null within brain and BH-FDR. The somata form two clusters on the sheet (lateral and medial, split at sheet x = 610; both brains are in both), so ρ is also reported within each cluster. An effect that survives within clusters is not just a two-cluster contrast.
- **Robust within clusters, mostly along sheet y (anterior-posterior):**
  - LGd: soma y vs LGd AP, ρ = −0.65 (within clusters −0.48 / −0.46);
  - LP: soma y vs LP DV, −0.63 (−0.50 / −0.50);
  - LD: soma y vs LD DV, −0.56 (−0.59 / −0.48);
  - SC: soma y vs SC DV, −0.67 (−0.55 / −0.36); soma y vs SC AP, +0.63 (+0.54 / +0.45);
  - cortical: RSPagl y→y +0.58 (+0.45 / +0.61), RSPd y→y +0.47 (+0.39 / +0.55), VISli y→y +0.48 (+0.42 / +0.56), VISal y→y −0.43 (−0.40 / −0.52), VISpm y→y +0.39 (+0.46 / +0.38), VISl soma y vs landing x −0.43 (−0.36 / −0.52).
  - VISp → LGd and VISp → SC topography are the expected positive controls, consistent with retinotopy.
- **Mostly between clusters, along sheet x (medial-lateral):**
  - LGd: soma x vs LGd LR, ρ = −0.61, but within clusters only −0.06 / −0.37;
  - LP: soma x vs LP LR, +0.55, within clusters −0.07 / +0.30;
  - SC: soma x vs SC AP, +0.72, within clusters +0.17 / +0.67.

  These medial-lateral mappings are carried largely by the difference between the two clusters, i.e. effectively 2 sites, and need more evenly sampled somata to confirm.

## Caveats
- **Clustered sampling.** Somata come in section stripes and two clusters. Model CIs and shuffle p-values treat neurons as independent, so they overstate certainty; the within-cluster ρ is the more conservative read.
- **Sparse detection.** Median 22 rolonies per neuron. Binary P depends on total rolonies, which the `log(nonvisp_count)` covariate and the ≥15 sensitivity analysis address.
- **Partial coverage of SSp-bfd, LD and RT,** even in 777552; absolute P for these is underestimated.
- **Imperfect type labels** (see report 03); hence the concordant-only and projection-class views.
- **Off-image rolonies.** Flatmap rolonies with `sl_x` > 1360 (other hemisphere) are excluded from cortical landing centroids.
- **Single-brain targets.** The 777552-only targets rest on one animal.
