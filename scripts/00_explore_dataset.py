"""00. First look at the Majeed et al. 2026 axonal BARseq2 package (Synapse syn77214049).

Inventories data/, then summarizes the three core objects:
  cells   - cc_cells_all_canon/  (every segmented cell, both brains)
  cohort  - proj_neurons_cohort.mat (analysed projection neurons)
  conn    - conn_dedup.mat (sparse cell x rolony linkage)
plus per-rolony fields (cc_bc_combined_canon/) and the pseudotime table.

Needs the unzipped Synapse package (deleted after scripts/02_export_core.py; re-download to rerun).
Run: conda run --no-capture-output -n barseq python -u scripts/00_explore_dataset.py
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from barseq.io import load_var, struct_to_dict
from barseq.paths import MAJEED26_DATA_DIR, RES_DIR, FIG_DIR

# ---- paths ----
DATA_DIR = MAJEED26_DATA_DIR
CELLS_DIR = DATA_DIR / "cc_cells_all_canon"
ROL_DIR = DATA_DIR / "cc_bc_combined_canon"
COHORT_FILE = DATA_DIR / "proj_neurons_cohort.mat"
CONN_FILE = DATA_DIR / "conn_dedup.mat"
PSEUDOTIME_FILE = DATA_DIR / "xco04_pseudotime" / "pseudotime_joined.mat"

OUT_RES = RES_DIR / "00_explore"
OUT_FIG = FIG_DIR / "00_explore"
INVENTORY_CSV = OUT_RES / "file_inventory.csv"
GENES_CSV = OUT_RES / "genes.csv"
SUBCLASS_CSV = OUT_RES / "subclass_counts.csv"
COHORT_CSV = OUT_RES / "cohort_neurons.csv"
COHORT_TARGETS_CSV = OUT_RES / "cohort_parent_area_counts.csv"
SUMMARY_TXT = OUT_RES / "summary.txt"
FIG_SUBCLASS = OUT_FIG / "subclass_counts.png"
FIG_ROLONIES = OUT_FIG / "cohort_rolonies_per_neuron.png"
FIG_PROJ = OUT_FIG / "cohort_projection_matrix.png"
FIG_SOMA = OUT_FIG / "cohort_soma_ccf.png"

LINES = []


def log(msg=""):
    print(msg, flush=True)
    LINES.append(str(msg))


def vec(x):
    return np.asarray(x).ravel()


def strings(x):
    """Flatten a decoded MATLAB string / cellstr array into a list of str."""
    return [str(vec(v)[0]) if isinstance(v, np.ndarray) else str(v) for v in vec(x)]


def as_csr(x):
    if not sp.issparse(x):
        raise TypeError(f"Expected a sparse matrix, got {type(x)}")
    return sp.csr_matrix(x)


def inventory():
    log("== A. File inventory of data/ ==")
    rows = [{"path": str(p.relative_to(DATA_DIR)), "top": p.relative_to(DATA_DIR).parts[0],
             "mb": p.stat().st_size / 1e6} for p in sorted(DATA_DIR.rglob("*")) if p.is_file()]
    df = pd.DataFrame(rows)
    df.to_csv(INVENTORY_CSV, index=False)
    by_top = df.groupby("top")["mb"].agg(["count", "sum"]).sort_values("sum", ascending=False)
    log(by_top.round(1).to_string())
    log(f"total: {len(df)} files, {df.mb.sum() / 1e3:.1f} GB")


def cells():
    log("\n== B. All segmented cells (cc_cells_all_canon) ==")
    brain = np.array(strings(load_var(CELLS_DIR / "brain_name.mat")))
    n = len(brain)
    log(f"cells: {n:,}")
    flags = {k: vec(load_var(CELLS_DIR / f"{k}.mat")).astype(bool)
             for k in ["is_barcoded", "verified_isbc", "tx_hq", "in_cohort"]}
    tab = pd.DataFrame({"brain": brain, **flags})
    log(tab.groupby("brain").agg(n=("brain", "size"), **{k: (k, "sum") for k in flags}).to_string())

    genes = load_var(CELLS_DIR / "genes.mat")
    gdf = pd.DataFrame({"gene": strings(genes[:, 0]), "codebook": strings(genes[:, 1])})
    gdf.to_csv(GENES_CSV, index=False)
    log(f"genes: {len(gdf)} -> {', '.join(gdf.gene)}")

    expmat = sp.csc_matrix(load_var(CELLS_DIR / "expmat.mat"))
    if expmat.shape != (n, len(gdf)):
        raise ValueError(f"expmat shape {expmat.shape} != (cells, genes) {(n, len(gdf))}")
    counts = vec(expmat.sum(axis=1))
    ngenes = np.diff(sp.csr_matrix(expmat).indptr)
    log(f"expmat: {expmat.shape}, nnz={expmat.nnz:,}, integer={np.all(expmat.data == np.round(expmat.data))}")
    log(f"counts/cell quantiles (0,25,50,75,99%): {np.percentile(counts, [0, 25, 50, 75, 99]).round(1)}")
    log(f"genes/cell quantiles (0,25,50,75,99%): {np.percentile(ngenes, [0, 25, 50, 75, 99]).round(1)}")
    log(f"zero-count cells: {(counts == 0).sum():,}")
    gene_tot = pd.Series(vec(expmat.sum(axis=0)), index=gdf.gene).sort_values(ascending=False)
    log(f"top 10 genes by total counts: {gene_tot.head(10).round(0).to_dict()}")

    sub_names = strings(load_var(CELLS_DIR / "subclass_names.mat"))
    clust_names = strings(load_var(CELLS_DIR / "clust_names.mat"))
    sub_idx = vec(load_var(CELLS_DIR / "subclass_idx.mat")).astype(int)
    clust_idx = vec(load_var(CELLS_DIR / "clust_idx.mat")).astype(int)
    log(f"subclass_idx range {sub_idx.min()}..{sub_idx.max()} over {len(sub_names)} names; "
        f"clust_idx range {clust_idx.min()}..{clust_idx.max()} over {len(clust_names)} names")
    # MATLAB 1-based; 0 = unassigned
    sub_lab = np.where(sub_idx > 0, np.array(sub_names + ["?"])[np.clip(sub_idx - 1, 0, len(sub_names))], "unassigned")
    sc = (pd.DataFrame({"subclass": sub_lab, "brain": brain, "in_cohort": flags["in_cohort"]})
          .groupby("subclass").agg(n_cells=("brain", "size"), n_cohort=("in_cohort", "sum"))
          .sort_values("n_cells", ascending=False))
    sc.to_csv(SUBCLASS_CSV)
    log(f"subclasses (n_cells, n_cohort), top 25:\n{sc.head(25).to_string()}")
    return sc


def cohort():
    log("\n== C. Projection-neuron cohort (proj_neurons_cohort.mat) ==")
    pn = struct_to_dict(load_var(COHORT_FILE, "pn"))
    meta = struct_to_dict(load_var(COHORT_FILE, "meta"))
    log(f"pn fields: {list(pn)}")
    log(f"meta n_777552={vec(meta['n_777552'])} n_824690={vec(meta['n_824690'])} n_final={vec(meta['n_final'])} "
        f"MIN_NONVISP={vec(meta['MIN_NONVISP'])} MIN_SLICES={vec(meta['MIN_SLICES'])}")
    n = len(vec(pn["cell_row"]))
    df = pd.DataFrame({
        "uid": strings(pn["uid"]), "brain": strings(pn["brain"]),
        "subclass": strings(pn["subclass"]), "clust": strings(pn["clust"]),
        "n_rolonies": vec(pn["n_rolonies"]), "nonvisp_count": vec(pn["nonvisp_count"]),
        "nslice_nonvisp": vec(pn["nslice_nonvisp"]), "soma_depth": vec(pn["soma_depth"]),
        "nm1_qc_pass": vec(pn["nm1_qc_pass"]).astype(bool), "tx_hq": vec(pn["tx_hq"]).astype(bool),
        "frac_contra": vec(pn["frac_contra"]),
    })
    ccf = np.asarray(pn["CCF"]).reshape(n, 3) if np.asarray(pn["CCF"]).shape[0] == n else np.asarray(pn["CCF"]).T
    df[["ccf_x", "ccf_y", "ccf_z"]] = ccf
    df.to_csv(COHORT_CSV, index=False)
    log(f"neurons: {n}; nm1_qc_pass: {df.nm1_qc_pass.sum()} (README cohort = 1,448)")
    log(df.groupby("brain").agg(n=("uid", "size"), qc_pass=("nm1_qc_pass", "sum")).to_string())
    log(f"subclass (qc-pass):\n{df[df.nm1_qc_pass].subclass.value_counts().to_string()}")
    log(f"n_rolonies quantiles (0,25,50,75,99,100%): {np.percentile(df.n_rolonies, [0, 25, 50, 75, 99, 100]).round(1)}")

    area_names = strings(pn["proj_area_names"])
    parent_names = strings(pn["proj_parent_names"])
    pm = as_csr(pn["proj_matparent"])
    if pm.shape != (n, len(parent_names)):
        raise ValueError(f"proj_matparent {pm.shape} != (neurons, parents) {(n, len(parent_names))}")
    log(f"proj_mat (neurons x areas): {as_csr(pn['proj_mat']).shape}; proj_matparent: {pm.shape}, nnz={pm.nnz}")
    qc = df.nm1_qc_pass.values
    tgt = pd.DataFrame({"parent_area": parent_names,
                        "total_rolonies": vec(pm[qc].sum(axis=0)),
                        "n_neurons": vec((pm[qc] > 0).sum(axis=0))}).sort_values("total_rolonies", ascending=False)
    tgt.to_csv(COHORT_TARGETS_CSV, index=False)
    log(f"top 25 parent areas (qc-pass neurons):\n{tgt.head(25).to_string(index=False)}")
    log(f"(first 10 of {len(area_names)} fine areas: {area_names[:10]})")
    return df, pm, tgt


def conn():
    log("\n== D. Cell x rolony linkage (conn_dedup.mat) ==")
    c = struct_to_dict(load_var(CONN_FILE, "conn"))
    for k, v in c.items():
        if sp.issparse(v):
            log(f"{k}: shape={v.shape}, nnz={v.nnz:,}")
        else:
            a = np.asarray(v)
            log(f"{k}: shape={a.shape}, dtype={a.dtype}, head={vec(a)[:3]}")


def rolonies():
    log("\n== E. Rolonies (cc_bc_combined_canon), light fields only ==")
    rbrain = np.array(strings(load_var(ROL_DIR / "brain.mat")))
    slc = vec(load_var(ROL_DIR / "slice.mat"))
    log(f"rolonies: {len(rbrain):,}")
    log(pd.DataFrame({"brain": rbrain, "slice": slc}).groupby("brain")
        .agg(n=("slice", "size"), n_slices=("slice", "nunique")).to_string())
    seq = load_var(ROL_DIR / "seq.mat")
    log(f"seq: {np.asarray(seq).shape} {np.asarray(seq).dtype}, values {np.unique(np.asarray(seq)[:100000])}")


def pseudotime():
    log("\n== F. Pseudotime table (xco04_pseudotime) ==")
    T = load_var(PSEUDOTIME_FILE, "T")
    log(f"shape {T.shape}; columns: {list(T.columns)}")
    log(T.describe().T.head(8).round(3).to_string())


def figures(sc, df, pm, tgt):
    fig, ax = plt.subplots(figsize=(10, 4))
    top = sc.head(30)
    ax.bar(top.index, top.n_cells, color="0.6", label="all cells")
    ax2 = ax.twinx()
    ax2.plot(top.index, top.n_cohort, "o", color="C3", label="cohort")
    ax.set_yscale("log"); ax.set_ylabel("cells (log)"); ax2.set_ylabel("cohort neurons", color="C3")
    ax.tick_params(axis="x", rotation=90)
    ax.set_title("Top 30 subclasses: all segmented cells vs projection cohort")
    fig.tight_layout(); fig.savefig(FIG_SUBCLASS, dpi=150); plt.close(fig)

    qc = df[df.nm1_qc_pass]
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.hist(np.log10(qc.n_rolonies), bins=50, color="0.4")
    ax.set_xlabel("log10 rolonies per neuron"); ax.set_ylabel("neurons")
    ax.set_title(f"Cohort (n={len(qc)}) rolonies per neuron")
    fig.tight_layout(); fig.savefig(FIG_ROLONIES, dpi=150); plt.close(fig)

    cols = tgt.head(30).index.values
    order = np.lexsort((-df.n_rolonies.values, df.subclass.values))
    order = order[df.nm1_qc_pass.values[order]]
    m = pm[order][:, cols].toarray()
    m = m / np.maximum(m.sum(axis=1, keepdims=True), 1)
    fig, ax = plt.subplots(figsize=(9, 7))
    ax.imshow(m, aspect="auto", cmap="Greys", vmax=np.percentile(m[m > 0], 95), interpolation="nearest")
    ax.set_xticks(range(len(cols)), tgt.parent_area.values[:30], rotation=90)
    subs = df.subclass.values[order]
    bounds = np.flatnonzero(subs[1:] != subs[:-1]) + 1
    for b in bounds:
        ax.axhline(b - 0.5, color="C3", lw=0.5)
    mids = np.r_[0, bounds] + np.diff(np.r_[0, bounds, len(subs)]) / 2
    ax.set_yticks(mids, subs[np.r_[0, bounds]], fontsize=6)
    ax.set_title("Cohort projection (row-normalized rolonies, top 30 parent areas)")
    fig.tight_layout(); fig.savefig(FIG_PROJ, dpi=150); plt.close(fig)

    fig, ax = plt.subplots(figsize=(5, 4))
    for b, g in qc.groupby("brain"):
        ax.scatter(g.ccf_z, g.ccf_y, s=3, label=b, alpha=0.6)
    ax.invert_yaxis(); ax.set_xlabel("CCF z"); ax.set_ylabel("CCF y (depth)")
    ax.legend(); ax.set_title("Cohort soma positions (CCF)")
    fig.tight_layout(); fig.savefig(FIG_SOMA, dpi=150); plt.close(fig)
    log(f"\nfigures -> {OUT_FIG}")


def main():
    if not DATA_DIR.exists():
        raise FileNotFoundError(f"{DATA_DIR} missing; unzip scripts.zip into {DATA_DIR.parent}")
    OUT_RES.mkdir(parents=True, exist_ok=True)
    OUT_FIG.mkdir(parents=True, exist_ok=True)
    inventory()
    sc = cells()
    df, pm, tgt = cohort()
    conn()
    rolonies()
    pseudotime()
    figures(sc, df, pm, tgt)
    SUMMARY_TXT.write_text("\n".join(LINES) + "\n")
    print(f"summary -> {SUMMARY_TXT}")


if __name__ == "__main__":
    main()
