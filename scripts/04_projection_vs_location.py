"""04. Projection vs soma location on the cortical sheet and in depth (plan/03_projection_visuals.md, part 2).

Neurons: qc-pass (nm1_qc_pass, 1,448). Sheet analyses use those with flatmap coords (sl_x, sl_y).
Measures per neuron x target (18 curated targets): P = projects (>=1 rolony); F = rolonies / nonvisp_count.

Coverage control: the two brains image different AP ranges (824690 misses the thalamus and anterior areas).
For each target, only neurons from brains whose imaged sections cover >= MIN_COVERAGE of the target volume
are used; if no brain does, the best-covered brain is used and the target is flagged 'partial'.

  2a sheet maps: projecting somata and kernel-smoothed P / F on the flatmap
  2b depth profiles: P (Wilson CI) and F by depth bin
  2c within-type control: depth profiles per type; logistic models with/without type (+ sensitivity)
  2d topography: soma position vs where in the target the axons land (shuffle null within brain),
     overall and within each of the two soma clusters on the sheet
Flatmap axes (checked on somata): sl_x ~ CCF LR (rho .93; lateral -> medial), sl_y ~ CCF AP (rho .79; anterior -> posterior).

Run: conda run --no-capture-output -n barseq python -u scripts/04_projection_vs_location.py
"""
import warnings

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import proportion_confint

from barseq.paths import CORE_DIR, RES_DIR, FIG_DIR
from barseq.projection import (TARGETS, TARGET_GROUP, GROUP_COLORS, MAIN_TYPES, EXPECTED_CLASS,
                               target_matrix, rolony_target, projection_class, target_coverage, covered_brains)
from barseq.plotting import draw_flatmap, flatmap_area_names, draw_flatmap_names

# ---- paths ----
COHORT_H5AD = CORE_DIR / "cohort.h5ad"
CELLS_H5AD = CORE_DIR / "cells.h5ad"
ROLONIES_CSV = CORE_DIR / "cohort_rolonies.csv.gz"
OUT_RES = RES_DIR / "04_projection_vs_location"
OUT_FIG = FIG_DIR / "04_projection_vs_location"
TARGET_CSV = OUT_RES / "target_counts.csv"
COVERAGE_CSV = OUT_RES / "target_coverage_by_brain.csv"
DEPTH_CSV = OUT_RES / "depth_profiles.csv"
DEPTH_TYPE_CSV = OUT_RES / "depth_profiles_by_type.csv"
MODEL_CSV = OUT_RES / "model_coefficients.csv"
TOPO_CSV = OUT_RES / "topography.csv"

# ---- parameters ----
SEED = 0
MIN_COVERAGE = 0.8        # fraction of target volume within 100 um (AP) of an imaged section
DEPTH_BINS = np.arange(0, 201, 20)
MIN_BIN_N = 10            # bins with fewer neurons are not shown
SMOOTH_H = 30             # flatmap px, Gaussian kernel sigma for sheet maps
SMOOTH_MIN_W = 3.0        # mask grid points with summed kernel weight below this
GRID_STEP = 3
MIN_POS = 30              # model a target only with >= this many positive and negative neurons
SENS_MIN_NONVISP = 15
TOPO_MIN_ROL = 2          # rolonies in a target to compute a neuron's landing centroid
TOPO_MIN_NEURONS = 15
N_PERM = 2000
CLUMP_SPLIT_X = 610       # sl_x gap between the lateral and medial soma clusters (see 2a_sheet_somata)
CORTICAL_TARGETS = [t for t, g in TARGET_GROUP.items() if g in ("Visual HVA", "RSP", "SSp-bfd")]
SUBCORT_TARGETS = ["LGd", "LP", "LD", "SC"]
COORD_LABEL = {"sx": "sheet x (lat→med)", "sy": "sheet y (ant→post)", "depth": "depth (pia→WM)"}


def savefig(fig, name):
    fig.savefig(OUT_FIG / f"{name}.png", dpi=180)
    fig.savefig(OUT_FIG / f"{name}.pdf")
    plt.close(fig)
    print(f"  fig {name}", flush=True)


def grid_axes(n, ncol=6, w=3.0, h=2.6):
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(w * ncol, h * nrow), squeeze=False)
    for ax in axes.ravel()[n:]:
        ax.set_visible(False)
    return fig, axes.ravel()


def tlabel(t, cov):
    brains, partial = cov[t]
    return f"{t} [{'+'.join(b[-3:] for b in brains)}{', partial' if partial else ''}]"


# ---------------- 2a sheet maps ----------------
def sheet_maps(d, P, F, names, crop, use, cov):
    gx = np.arange(crop[0][0], crop[0][1], GRID_STEP)
    gy = np.arange(crop[1][0], crop[1][1], GRID_STEP)
    GX, GY = np.meshgrid(gx, gy)
    on = d.sx.notna()
    W_all = np.exp(-(((GX.ravel()[:, None] - d.sx[on].values) ** 2 + (GY.ravel()[:, None] - d.sy[on].values) ** 2)
                     / (2 * SMOOTH_H ** 2)))
    don = d[on]

    fig, axes = grid_axes(len(TARGETS))
    for ax, t in zip(axes, TARGETS):
        draw_flatmap(ax, *crop)
        draw_flatmap_names(ax, names)
        dd = don[use[t][on].values]
        y = P.loc[dd.index, t].values.astype(bool)
        ax.scatter(dd.sx[~y], dd.sy[~y], s=3, c="0.8", linewidths=0, zorder=2)
        ax.scatter(dd.sx[y], dd.sy[y], s=5, c=GROUP_COLORS[TARGET_GROUP[t]], linewidths=0, zorder=3)
        ax.set_title(f"{tlabel(t, cov)}: {y.sum()}/{len(y)}", fontsize=7)
        ax.set_xlabel(""); ax.set_ylabel("")
    fig.suptitle("2a. Somata projecting (≥1 rolony) to each target on the cortical flatmap "
                 "(x: lateral → medial, y: anterior → posterior)\n"
                 f"only brains covering ≥{MIN_COVERAGE:.0%} of the target ([brains]); 'partial' = best brain < {MIN_COVERAGE:.0%}",
                 fontsize=10)
    fig.tight_layout()
    savefig(fig, "2a_sheet_somata")

    for meas, M, cmap in [("P", P, "viridis"), ("F", F, "magma")]:
        fig, axes = grid_axes(len(TARGETS))
        for ax, t in zip(axes, TARGETS):
            keep = use[t][on].values
            W = W_all[:, keep]
            wsum = W.sum(1)
            z = (W @ M.loc[don.index[keep], t].values) / np.where(wsum > 0, wsum, np.nan)
            z[wsum < SMOOTH_MIN_W] = np.nan
            Z = z.reshape(GX.shape)
            vmax = np.nanpercentile(Z, 99) if np.isfinite(Z).any() else 1
            im = ax.imshow(Z, origin="upper", extent=(gx[0], gx[-1], gy[-1], gy[0]), cmap=cmap, vmin=0,
                           vmax=max(vmax, 1e-3), zorder=0, interpolation="nearest")
            draw_flatmap(ax, *crop)
            draw_flatmap_names(ax, names)
            ax.set_title(tlabel(t, cov), fontsize=7); ax.set_xlabel(""); ax.set_ylabel("")
            fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        what = "P(projects)" if meas == "P" else "mean fraction of non-VISp rolonies"
        fig.suptitle(f"2a. Kernel-smoothed {what} by soma position (σ={SMOOTH_H} flatmap px; masked where summed "
                     f"weight < {SMOOTH_MIN_W}; covering brains only)", fontsize=10)
        fig.tight_layout()
        savefig(fig, f"2a_sheet_smoothed_{meas}")


# ---------------- 2b depth profiles ----------------
def depth_table(d, P, F, use, group=None):
    rows = []
    for t in TARGETS:
        dt = d[use[t].loc[d.index]]
        b = pd.cut(dt.depth, DEPTH_BINS, include_lowest=True)
        keys = b if group is None else [dt[group], b]
        for key, idx in dt.groupby(keys, observed=True).groups.items():
            bin_ = key if group is None else key[1]
            n, k = len(idx), int(P.loc[idx, t].sum())
            lo, hi = proportion_confint(k, n, method="wilson")
            row = {"target": t, "depth_mid": bin_.mid, "n": n, "k": k, "P": k / n, "P_lo": lo, "P_hi": hi,
                   "F": F.loc[idx, t].mean()}
            if group is not None:
                row[group] = key[0]
            rows.append(row)
    out = pd.DataFrame(rows)
    out["depth_mid"] = out.depth_mid.round().astype(int)
    return out


def depth_figs(tab, cov):
    tab = tab[tab.n >= MIN_BIN_N]
    fig, axes = grid_axes(len(TARGETS))
    for ax, t in zip(axes, TARGETS):
        s = tab[tab.target == t]
        c = GROUP_COLORS[TARGET_GROUP[t]]
        ax.fill_betweenx(s.depth_mid, s.P_lo, s.P_hi, color=c, alpha=0.25)
        ax.plot(s.P, s.depth_mid, "o-", color=c, ms=3)
        ax.set_ylim(200, 0); ax.set_xlim(0, None)
        ax.set_title(f"{tlabel(t, cov)} n={s.n.sum()}", fontsize=7)
        ax.set_xlabel("P(projects)"); ax.set_ylabel("depth (0=pia)")
    fig.suptitle(f"2b. P(projects) vs soma depth (95% Wilson CI; bins of 20; covering brains only; bins < {MIN_BIN_N} hidden)",
                 fontsize=10)
    fig.tight_layout()
    savefig(fig, "2b_depth_curves")

    cols = DEPTH_BINS[:-1] + 10
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.5))
    for ax, meas in zip(axes, ["P", "F"]):
        M = tab.pivot(index="target", columns="depth_mid", values=meas).reindex(index=list(TARGETS), columns=cols)
        im = ax.imshow(M.values, aspect="auto", cmap="viridis" if meas == "P" else "magma")
        ax.set_yticks(range(len(M)), [tlabel(t, cov) for t in M.index], fontsize=7)
        ax.set_xticks(range(len(cols)), [str(c) for c in cols], fontsize=8)
        ax.set_xlabel("soma depth bin centre (0 = pia, 200 = white matter)")
        ax.set_title("P(projects)" if meas == "P" else "mean fraction of non-VISp rolonies", fontsize=10)
        fig.colorbar(im, ax=ax, fraction=0.04)
    allb = tab[tab.target == "VISl"].set_index("depth_mid").n.reindex(cols)
    fig.suptitle("2b. Targets x depth (covering brains only). Neurons per bin (both brains): "
                 + ", ".join(f"{c}:{int(n) if pd.notna(n) else 0}" for c, n in allb.items()), fontsize=9)
    fig.tight_layout()
    savefig(fig, "2b_depth_heatmap")


def depth_by_type_fig(tab, cov):
    tab = tab[tab.n >= MIN_BIN_N]
    cols = DEPTH_BINS[:-1] + 10
    fig, axes = plt.subplots(1, len(MAIN_TYPES), figsize=(3.2 * len(MAIN_TYPES), 6.5), sharey=True)
    for ax, ty in zip(axes, MAIN_TYPES):
        s = tab[tab.subclass == ty]
        M = s.pivot(index="target", columns="depth_mid", values="P").reindex(index=list(TARGETS), columns=cols)
        im = ax.imshow(M.values, aspect="auto", cmap="viridis", vmin=0, vmax=1)
        ax.set_xticks(range(len(cols)), [str(c) for c in cols], fontsize=6, rotation=90)
        ax.set_yticks(range(len(M)), [tlabel(t, cov) for t in M.index], fontsize=7)
        ns = s[s.target == "VISl"].n.sum()
        ax.set_title(f"{ty} (n={ns})", fontsize=9)
        ax.set_xlabel("depth bin")
    fig.colorbar(im, ax=axes, fraction=0.015, label="P(projects)")
    fig.suptitle(f"2c. P(projects) by depth within type (qc & tx_hq; covering brains only; bins < {MIN_BIN_N} neurons blank)",
                 fontsize=11)
    savefig(fig, "2c_depth_by_type")


# ---------------- 2c models ----------------
def fit_models(d, P, use):
    m = d[d.sx.notna() & d.subclass.isin(MAIN_TYPES) & d.tx_hq].copy()
    for c in ["sx", "sy", "depth"]:
        m[c] = (m[c] - m[c].mean()) / m[c].std()
    m["lognv"] = np.log(m.nonvisp_count)
    m["subclass"] = m.subclass.astype(str)
    m["brain"] = m.brain.astype(str)
    conc = (m.proj_class == m.subclass.map(EXPECTED_CLASS)).values
    allt = list(TARGETS)
    variants = {  # name -> (type term, neuron mask, targets)
        "location only": ("", np.ones(len(m), bool), allt),
        "+ type": (" + C(subclass)", np.ones(len(m), bool), allt),
        # concordance is defined by IT/ET/CT target classes -> circular for subcortical targets
        "+ type, concordant only": (" + C(subclass)", conc, CORTICAL_TARGETS),
        f"+ type, nonvisp ≥ {SENS_MIN_NONVISP}": (" + C(subclass)", (m.nonvisp_count >= SENS_MIN_NONVISP).values, allt),
    }
    rows = []
    for vname, (tterm, keep, targets) in variants.items():
        for t in targets:
            mm = m[keep & use[t].loc[m.index].values]
            yv = P.loc[mm.index, t].values
            if yv.sum() < MIN_POS or (len(yv) - yv.sum()) < MIN_POS:
                rows += [{"model": vname, "target": t, "coord": c, "n": len(mm), "n_pos": int(yv.sum()),
                          "status": "too few positives"} for c in ["sx", "sy", "depth"]]
                continue
            bterm = " + C(brain)" if mm.brain.nunique() > 1 else ""
            dat = mm.assign(yv=yv)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                try:
                    res = smf.glm(f"yv ~ sx + sy + depth{tterm}{bterm} + lognv", data=dat,
                                  family=sm.families.Binomial()).fit()
                    status = "ok" if res.converged else "not converged"
                except Exception as e:  # e.g. perfect separation -> recorded, not silently dropped
                    res, status = None, f"failed: {type(e).__name__}"
                if any("separation" in str(x.message).lower() for x in w):
                    status = "separation warning"
            for c in ["sx", "sy", "depth"]:
                r = {"model": vname, "target": t, "coord": c, "n": len(dat), "n_pos": int(yv.sum()), "status": status,
                     "brains": "+".join(sorted(mm.brain.unique()))}
                if res is not None:
                    ci = res.conf_int().loc[c]
                    r.update(coef=res.params[c], lo=ci[0], hi=ci[1], p=res.pvalues[c])
                rows.append(r)
    out = pd.DataFrame(rows)
    out["q"] = np.nan
    for v, g in out[out.p.notna() & (out.status == "ok")].groupby("model"):
        out.loc[g.index, "q"] = multipletests(g.p, method="fdr_bh")[1]
    print(f"  models: {len(m)} neurons; status counts: "
          f"{out.drop_duplicates(['model', 'target']).status.value_counts().to_dict()}", flush=True)
    return out


def model_fig(coefs, cov):
    models = list(dict.fromkeys(coefs.model))
    fig, axes = plt.subplots(1, len(models), figsize=(4.4 * len(models), 7.5), sharey=True)
    lim = np.nanpercentile(np.abs(coefs.coef[coefs.status == "ok"]), 98)
    for ax, mname in zip(axes, models):
        s = coefs[coefs.model == mname]
        C = s.pivot(index="target", columns="coord", values="coef").reindex(index=list(TARGETS), columns=["sx", "sy", "depth"])
        Q = s.pivot(index="target", columns="coord", values="q").reindex(index=list(TARGETS), columns=["sx", "sy", "depth"])
        N = s.drop_duplicates("target").set_index("target").n.reindex(list(TARGETS))
        bad = s[s.status != "ok"].target.unique()
        C.loc[C.index.isin(bad)] = np.nan
        im = ax.imshow(C.values, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
        for i in range(C.shape[0]):
            for j in range(C.shape[1]):
                if np.isfinite(C.values[i, j]):
                    q = Q.values[i, j]
                    star = "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""
                    ax.text(j, i, f"{C.values[i, j]:.2f}{star}", ha="center", va="center", fontsize=6)
                else:
                    ax.text(j, i, "–", ha="center", va="center", fontsize=6, color="0.5")
        ax.set_xticks(range(3), [COORD_LABEL[c] for c in C.columns], fontsize=7, rotation=20)
        ax.set_yticks(range(len(C)), [f"{tlabel(t, cov)} n={int(n) if pd.notna(n) else 0}" for t, n in N.items()],
                      fontsize=6)
        ax.set_title(mname, fontsize=9)
    fig.colorbar(im, ax=axes, fraction=0.02, label="log-odds per SD")
    fig.suptitle("2c. Logistic P(projects) ~ sheet x + sheet y + depth [+ type] [+ brain] + log(non-VISp rolonies)\n"
                 "main types, qc & tx_hq, on flatmap, covering brains only; BH-FDR within model: * <.05 ** <.01 *** <.001; "
                 "– = too few positives / not fitted (concordant-only: cortical targets only, circular otherwise)",
                 fontsize=9)
    savefig(fig, "2c_model_coefficients")


# ---------------- 2d topography ----------------
def perm_spearman(x, y, brain, rng):
    rho = spearmanr(x, y)[0]
    null = np.empty(N_PERM)
    groups = [np.flatnonzero(brain == b) for b in np.unique(brain)]
    for i in range(N_PERM):
        xp = x.copy()
        for g in groups:
            xp[g] = x[rng.permutation(g)]
        null[i] = spearmanr(xp, y)[0]
    return rho, (1 + (np.abs(null) >= abs(rho)).sum()) / (N_PERM + 1)


def topography(d, rol, use, rng):
    rol = rol.assign(target=rolony_target(rol))
    rows, pts = [], {}
    specs = [(t, "sl", ["sl_x", "sl_y"]) for t in CORTICAL_TARGETS] + \
            [(t, "ccf", ["ccf_ap", "ccf_dv", "ccf_lr"]) for t in SUBCORT_TARGETS]
    for t, space, cols in specs:
        r = rol[(rol.target == t) & rol.uid.isin(d.index[use[t]])].dropna(subset=cols)
        if space == "sl":
            r = r[r.sl_x < 1360]
        agg = r.groupby("uid")[cols].agg(["mean", "size"])
        cen = agg.xs("mean", axis=1, level=1)[agg[(cols[0], "size")] >= TOPO_MIN_ROL]
        cen = cen.join(d[["sx", "sy", "brain"]], how="inner").dropna(subset=["sx", "sy"])
        if len(cen) < TOPO_MIN_NEURONS:
            continue
        cen["clump"] = np.where(cen.sx < CLUMP_SPLIT_X, "lateral", "medial")
        pts[t] = (space, cen)
        for sc in ["sx", "sy"]:
            for tc in cols:
                rho, p = perm_spearman(cen[sc].values, cen[tc].values, cen.brain.astype(str).values, rng)
                row = {"target": t, "space": space, "soma": sc, "landing": tc, "n": len(cen), "rho": rho, "p_perm": p}
                for cl, g in cen.groupby("clump"):
                    row[f"rho_{cl}"] = spearmanr(g[sc], g[tc])[0] if len(g) >= TOPO_MIN_NEURONS else np.nan
                    row[f"n_{cl}"] = len(g)
                rows.append(row)
    out = pd.DataFrame(rows)
    out["q"] = multipletests(out.p_perm, method="fdr_bh")[1]
    return out, pts


def topo_title(row):
    within = ", ".join(f"{c[:3]} {row[f'rho_{c}']:.2f}" for c in ["lateral", "medial"] if pd.notna(row.get(f"rho_{c}")))
    return f"ρ={row.rho:.2f} q={row.q:.3g} n={row.n}\nwithin clump: {within or 'n/a'}"


def topo_figs(topo, pts, cov):
    cort = [t for t in CORTICAL_TARGETS if t in pts]
    for sc, lc, name in [("sx", "sl_x", "x"), ("sy", "sl_y", "y")]:
        fig, axes = grid_axes(len(cort), ncol=5, w=3.1, h=3.2)
        for ax, t in zip(axes, cort):
            cen = pts[t][1]
            for b, g in cen.groupby("brain", observed=True):
                ax.scatter(g[sc], g[lc], s=6, alpha=0.7, label=b, linewidths=0)
            ax.axvline(CLUMP_SPLIT_X, color="0.85", lw=0.5) if sc == "sx" else None
            row = topo[(topo.target == t) & (topo.soma == sc) & (topo.landing == lc)].iloc[0]
            ax.set_title(f"{tlabel(t, cov)}\n{topo_title(row)}", fontsize=7)
            ax.set_xlabel(f"soma sheet {name}", fontsize=7); ax.set_ylabel(f"landing sheet {name}", fontsize=7)
        axes[0].legend(fontsize=6, markerscale=2)
        fig.suptitle(f"2d. Topography: soma flatmap {name} vs centroid flatmap {name} of its rolonies in each target "
                     f"(≥{TOPO_MIN_ROL} rolonies; shuffle within brain, BH-FDR; within-clump ρ split at x={CLUMP_SPLIT_X})",
                     fontsize=9)
        fig.tight_layout()
        savefig(fig, f"2d_topography_cortex_{name}")

    sub = [t for t in SUBCORT_TARGETS if t in pts]
    land = ["ccf_ap", "ccf_dv", "ccf_lr"]
    fig, axes = plt.subplots(len(sub), 6, figsize=(18, 3.2 * len(sub)), squeeze=False)
    for i, t in enumerate(sub):
        cen = pts[t][1]
        for j, (sc, lc) in enumerate([(s, l) for s in ["sx", "sy"] for l in land]):
            ax = axes[i, j]
            for b, g in cen.groupby("brain", observed=True):
                ax.scatter(g[sc], g[lc], s=6, alpha=0.7, label=b, linewidths=0)
            row = topo[(topo.target == t) & (topo.soma == sc) & (topo.landing == lc)].iloc[0]
            ax.set_title(f"{tlabel(t, cov)}: {topo_title(row)}", fontsize=7)
            ax.set_xlabel(f"soma sheet {sc[1]}", fontsize=7); ax.set_ylabel(f"landing {lc}", fontsize=7)
        axes[i, 0].legend(fontsize=6, markerscale=2)
    fig.suptitle("2d. Topography in subcortical targets: soma flatmap x/y vs CCF centroid of its rolonies in the target "
                 "(covering brains only)", fontsize=10)
    fig.tight_layout()
    savefig(fig, "2d_topography_subcortical")


def main():
    OUT_RES.mkdir(parents=True, exist_ok=True)
    OUT_FIG.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    co = ad.read_h5ad(COHORT_H5AD)
    co = co[co.obs.nm1_qc_pass].copy()
    T = target_matrix(co)
    T.to_csv(TARGET_CSV)
    d = co.obs.rename(columns={"sl_x": "sx", "sl_y": "sy", "soma_depth": "depth"})
    d["proj_class"] = projection_class(co.obs)
    d["brain"] = d.brain.astype(str)
    P = (T > 0).astype(int)
    F = T.div(d.nonvisp_count, axis=0)

    cells_obs = ad.read_h5ad(CELLS_H5AD, backed="r").obs[["brain", "slice", "ccf_ap"]]
    coverage = target_coverage(cells_obs)
    cov = covered_brains(coverage, MIN_COVERAGE)
    coverage.assign(used=[ "+".join(cov[t][0]) for t in coverage.index],
                    partial=[cov[t][1] for t in coverage.index]).to_csv(COVERAGE_CSV)
    print(coverage.round(2).assign(used=[cov[t][0] for t in coverage.index]).to_string(), flush=True)
    use = {t: d.brain.isin(cov[t][0]) for t in TARGETS}  # per-target neuron mask

    rol = pd.read_csv(ROLONIES_CSV)
    rol = rol[rol.uid.isin(d.index)]
    names = flatmap_area_names(rol)
    on = d.sx.notna()
    crop = ((d.sx[on].min() - 60, d.sx[on].max() + 60), (d.sy[on].min() - 60, d.sy[on].max() + 60))
    print(f"neurons {len(d)}, on flatmap {on.sum()}, with depth {d.depth.notna().sum()}", flush=True)

    print("2a", flush=True)
    sheet_maps(d, P, F, names, crop, use, cov)

    print("2b", flush=True)
    dz = d[d.depth.notna()]
    tab = depth_table(dz, P, F, use)
    tab.to_csv(DEPTH_CSV, index=False)
    depth_figs(tab, cov)

    print("2c", flush=True)
    dt = dz[dz.tx_hq & dz.subclass.isin(MAIN_TYPES)].copy()
    dt["subclass"] = dt.subclass.astype(str)
    tabt = depth_table(dt, P, F, use, group="subclass")
    tabt.to_csv(DEPTH_TYPE_CSV, index=False)
    depth_by_type_fig(tabt, cov)
    coefs = fit_models(d, P, use)
    coefs.to_csv(MODEL_CSV, index=False)
    model_fig(coefs, cov)

    print("2d", flush=True)
    topo, pts = topography(d, rol, use, rng)
    topo.to_csv(TOPO_CSV, index=False)
    topo_figs(topo, pts, cov)
    print(f"tables -> {OUT_RES}\nfigures -> {OUT_FIG}")


if __name__ == "__main__":
    main()
