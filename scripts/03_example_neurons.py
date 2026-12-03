"""03. Example neurons: soma connected to its matched axonal rolonies (plan/03_projection_visuals.md, part 1).

Picks the top 2 neurons by non-VISp rolony count for each main excitatory type (qc-pass & tx_hq).
For each neuron: dorsal / sagittal / coronal CCF views (soma -> rolony lines, coloured by target group),
cortical flatmap (cortical rolonies), and rolonies per target. Plus an overview of all examples.

Run: conda run --no-capture-output -n barseq python -u scripts/03_example_neurons.py
"""
import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from barseq.paths import CORE_DIR, RES_DIR, FIG_DIR
from barseq.projection import TARGETS, TARGET_GROUP, GROUP_COLORS, target_matrix, rolony_group
from barseq.plotting import draw_outline, setup_view, view_xy, draw_flatmap, flatmap_area_names, draw_flatmap_names

# ---- paths ----
COHORT_H5AD = CORE_DIR / "cohort.h5ad"
ROLONIES_CSV = CORE_DIR / "cohort_rolonies.csv.gz"
OUT_RES = RES_DIR / "03_example_neurons"
OUT_FIG = FIG_DIR / "03_example_neurons"
EXAMPLES_CSV = OUT_RES / "examples.csv"

TYPES = ["L2_3_IT", "L4_5_IT", "L5_IT", "L6_IT", "L5_ET", "L6_CT"]
N_PER_TYPE = 2
N_OTHER = 5  # named non-target areas shown in the bar panel
VIEW_NAMES = ["dorsal", "sagittal", "coronal"]
TYPE_COLORS = dict(zip(TYPES, ["#e6ab02", "#66a61e", "#1b9e77", "#7570b3", "#d95f02", "#e7298a"]))
FLAT_CLIP = 1360  # flatmap image size; rolonies beyond it (other hemisphere) are not drawn


def projection_class(obs):
    """Authors' projection-class flags -> one label: IT only / ET / CT / none."""
    return np.select([obs.proj_has_itproj & ~obs.proj_has_etproj & ~obs.proj_has_ctproj,
                      obs.proj_has_etproj, obs.proj_has_ctproj], ["IT only", "ET", "CT"], "none/mixed")


def select_examples(obs):
    pool = obs[obs.nm1_qc_pass & obs.tx_hq]
    rows = []
    for t in TYPES:
        sub = pool[pool.subclass == t].sort_values("nonvisp_count", ascending=False).head(N_PER_TYPE)
        if len(sub) < N_PER_TYPE:
            raise ValueError(f"Only {len(sub)} neurons of type {t}")
        rows.append(sub)
    ex = pd.concat(rows)
    ex["proj_class"] = projection_class(ex)
    return ex[["brain", "subclass", "clust", "proj_class", "n_rolonies", "nonvisp_count", "nslice_nonvisp",
               "soma_depth", "ccf_ap", "ccf_dv", "ccf_lr", "sl_x", "sl_y"]]


def draw_backdrop(ax, view):
    """Outlines + axis setup; call once per axis (setup_view inverts the y axis)."""
    draw_outline(ax, view, "root")
    draw_outline(ax, view, "TH", colors="0.8", linestyles="dotted")
    draw_outline(ax, view, "VISp", colors="k", linewidths=0.5, linestyles="dashed")
    setup_view(ax, view)


def draw_view(ax, view, soma, rol, color=None, lw=0.4):
    sx, sy = view_xy(soma, view)
    rx, ry = view_xy(rol, view)
    cols = rol["group"].map(GROUP_COLORS).to_numpy() if color is None else np.full(len(rol), color, dtype=object)
    for x, y, c in zip(rx, ry, cols):
        ax.plot([sx[0], x], [sy[0], y], color=c, lw=lw, alpha=0.5, zorder=2)
    ax.scatter(rx, ry, s=6, c=list(cols), zorder=3, linewidths=0)
    ax.scatter(sx, sy, s=60, marker="*", c="k" if color is None else color, edgecolors="w", linewidths=0.5, zorder=4)


def draw_flat(ax, soma, rol, lims, names):
    draw_flatmap(ax, *lims)
    draw_flatmap_names(ax, names)
    r = rol.dropna(subset=["sl_x", "sl_y"])
    r = r[(r.sl_x < FLAT_CLIP) & (r.sl_y < FLAT_CLIP)]
    cols = r["group"].map(GROUP_COLORS).to_numpy()
    if pd.notna(soma.sl_x.iloc[0]):
        for x, y, c in zip(r.sl_x, r.sl_y, cols):
            ax.plot([soma.sl_x.iloc[0], x], [soma.sl_y.iloc[0], y], color=c, lw=0.4, alpha=0.5, zorder=2)
        ax.scatter(soma.sl_x, soma.sl_y, s=60, marker="*", c="k", edgecolors="w", linewidths=0.5, zorder=4)
    else:
        ax.text(0.02, 0.02, "soma not on flatmap", transform=ax.transAxes, fontsize=7)
    ax.scatter(r.sl_x, r.sl_y, s=6, c=list(cols), zorder=3, linewidths=0)


def draw_bars(ax, counts, rol):
    """18 targets, then the top N_OTHER non-target non-VISp parent areas, then the remainder."""
    oth = rol.loc[rol.group == "Other non-VISp", "parent"].value_counts()
    top = oth.head(N_OTHER)
    names = list(TARGETS) + [f"{a} (other)" for a in top.index] + ["rest of other"]
    vals = list(counts[list(TARGETS)].to_numpy()) + list(top.to_numpy()) + [oth.iloc[N_OTHER:].sum()]
    cols = [GROUP_COLORS[TARGET_GROUP[t]] for t in TARGETS] + [GROUP_COLORS["Other non-VISp"]] * (len(top) + 1)
    ax.barh(range(len(names)), vals, color=cols)
    ax.set_yticks(range(len(names)), names, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("rolonies")
    ax.set_title("rolonies per target", fontsize=9)


def flatmap_limits(rol):
    r = rol.dropna(subset=["sl_x", "sl_y"])
    r = r[(r.sl_x < FLAT_CLIP) & (r.sl_y < FLAT_CLIP)]
    lo = np.percentile(r[["sl_x", "sl_y"]], 0.5, axis=0) - 40
    hi = np.percentile(r[["sl_x", "sl_y"]], 99.5, axis=0) + 40
    return (lo[0], hi[0]), (lo[1], hi[1])


def legend_handles():
    return [Line2D([], [], marker="o", ls="", color=c, label=g) for g, c in GROUP_COLORS.items()] + \
        [Line2D([], [], marker="*", ls="", color="k", ms=10, label="soma")]


def main():
    OUT_RES.mkdir(parents=True, exist_ok=True)
    OUT_FIG.mkdir(parents=True, exist_ok=True)
    co = ad.read_h5ad(COHORT_H5AD)
    T = target_matrix(co)
    rol = pd.read_csv(ROLONIES_CSV)
    rol["group"] = rolony_group(rol)
    lims = flatmap_limits(rol)
    names = flatmap_area_names(rol)

    ex = select_examples(co.obs)
    ex.to_csv(EXAMPLES_CSV)
    print(ex[["subclass", "brain", "nonvisp_count", "soma_depth"]].to_string())

    for uid, row in ex.iterrows():
        soma = co.obs.loc[[uid]]
        r = rol[rol.uid == uid]
        if len(r) != int(row.n_rolonies):
            raise ValueError(f"{uid}: {len(r)} rolony rows != n_rolonies {row.n_rolonies}")
        fig, axes = plt.subplots(1, 5, figsize=(24, 4.8), gridspec_kw={"width_ratios": [1, 1.2, 1, 1.2, 0.6]})
        for ax, v in zip(axes[:3], VIEW_NAMES):
            draw_view(ax, v, soma, r)
        draw_flat(axes[3], soma, r, lims, names)
        if r.is_nonvisp.sum() != int(row.nonvisp_count):
            raise ValueError(f"{uid}: is_nonvisp rows != nonvisp_count")
        for ax, v in zip(axes[:3], VIEW_NAMES):
            draw_backdrop(ax, v)
        draw_bars(axes[4], T.loc[uid], r)
        fig.legend(handles=legend_handles(), loc="lower center", ncol=9, fontsize=8, frameon=False)
        fig.suptitle(f"{uid}  |  {row.subclass} ({row.clust}), projection class: {row.proj_class}  |  brain {row.brain}  |  depth {row.soma_depth:.0f}/200  |  "
                     f"{int(row.n_rolonies)} rolonies, {int(row.nonvisp_count)} non-VISp", fontsize=10)
        fig.tight_layout(rect=(0, 0.06, 1, 0.95))
        stem = f"{row.subclass}_{uid}"
        fig.savefig(OUT_FIG / f"{stem}.png", dpi=200)
        fig.savefig(OUT_FIG / f"{stem}.pdf")
        plt.close(fig)
        print(f"wrote {stem}", flush=True)

    # overview: all examples, coloured by type, rolonies of each neuron in its type colour
    fig, axes = plt.subplots(1, 3, figsize=(18, 6), gridspec_kw={"width_ratios": [1, 1.2, 1]})
    for ax, v in zip(axes, VIEW_NAMES):
        draw_backdrop(ax, v)
        for uid, row in ex.iterrows():
            draw_view(ax, v, co.obs.loc[[uid]], rol[rol.uid == uid], color=TYPE_COLORS[row.subclass], lw=0.3)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=t) for t, c in TYPE_COLORS.items()],
               loc="lower center", ncol=6, fontsize=9, frameon=False)
    fig.suptitle(f"{len(ex)} example VISp neurons ({N_PER_TYPE} per type, most non-VISp rolonies), soma -> rolonies", fontsize=11)
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    fig.savefig(OUT_FIG / "overview.png", dpi=200)
    fig.savefig(OUT_FIG / "overview.pdf")
    plt.close(fig)
    print(f"figures -> {OUT_FIG}")


if __name__ == "__main__":
    main()
