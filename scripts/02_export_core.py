"""02. Export the analysis-ready core of the Majeed et al. 2026 package to h5ad/csv.

Outputs (CORE_DIR = local_data/res/02_export_core/):
  cohort.h5ad            1,512 projection neurons x 109 genes. obs: labels, position, QC
                         (paper cohort = obs.nm1_qc_pass, 1,448). obsm: projection matrices
                         (rolony counts) with column names in uns.
  cohort_rolonies.csv.gz every matched axonal rolony of those neurons (+ uid)
  cells.h5ad             all 6,866,714 segmented cells x 109 genes, light obs
  pseudotime_it.csv.gz   authors' IT pseudotime / PCs / UMAP table
  ref/, abc_mapping/, source_docs/  copied lookups and package docs

Needs the unzipped Synapse package (syn77214049) at MAJEED26_DATA_DIR.
Run: conda run --no-capture-output -n barseq python -u scripts/02_export_core.py
"""
import shutil

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from barseq.io import load_var, struct_to_dict, to_str
from barseq.paths import MAJEED26_DATA_DIR, MAJEED26_DIR, CORE_DIR

# ---- paths ----
CELLS_DIR = MAJEED26_DATA_DIR / "cc_cells_all_canon"
COHORT_FILE = MAJEED26_DATA_DIR / "proj_neurons_cohort.mat"
PSEUDOTIME_FILE = MAJEED26_DATA_DIR / "xco04_pseudotime" / "pseudotime_joined.mat"
REF_FILES = [MAJEED26_DATA_DIR / "ref" / "ccf_files" / f for f in [
    "structure_tree_safe_2017.csv", "annotation_25_2017.nrrd", "CCF_ontology.json",
    "flatmap_butterfly.nrrd", "flatmap_butterfly.h5", "flatmap_borders.mat", "avg_layer_depths.json"]]
ABC_FILES = sorted((MAJEED26_DATA_DIR / "xck_abc_mapping").glob("*harmony_predictions.csv.gz")) + \
    sorted((MAJEED26_DATA_DIR / "ref" / "abc_atlas").rglob("*.csv"))
DOC_FILES = [MAJEED26_DATA_DIR.parent / f for f in ["README.md", "LICENSE-DATA", "CITATION.cff"]] + \
    [MAJEED26_DATA_DIR / f for f in ["SEED_DATA.md", "EXTERNAL_DATA.md"]] + [MAJEED26_DIR / "manifest.csv"]

COHORT_H5AD = CORE_DIR / "cohort.h5ad"
ROLONIES_CSV = CORE_DIR / "cohort_rolonies.csv.gz"
CELLS_H5AD = CORE_DIR / "cells.h5ad"
PSEUDOTIME_CSV = CORE_DIR / "pseudotime_it.csv.gz"
REF_OUT, ABC_OUT, DOC_OUT = CORE_DIR / "ref", CORE_DIR / "abc_mapping", CORE_DIR / "source_docs"

CCF_COLS = ["ccf_ap", "ccf_dv", "ccf_lr"]  # 25 um voxels; order as in pn.rolonies tables
SL_COLS = ["sl_x", "sl_y", "sl_z"]          # cortical streamline coordinates


def vec(x):
    return np.asarray(x).ravel()


def rows(x, n, k):
    """Return an (n, k) array whether MATLAB stored it as (n, k) or (k, n)."""
    a = np.asarray(x)
    if a.shape == (n, k):
        return a
    if a.shape == (k, n):
        return a.T
    raise ValueError(f"Expected shape ({n},{k}) or ({k},{n}), got {a.shape}")


def labels(idx, names):
    """MATLAB 1-based index -> label; 0 -> 'NA'."""
    idx = vec(idx).astype(int)
    lut = np.r_[["NA"], names].astype(object)
    if idx.min() < 0 or idx.max() > len(names):
        raise ValueError(f"index range {idx.min()}..{idx.max()} outside 0..{len(names)}")
    return pd.Categorical(lut[idx], categories=lut)


def gene_table():
    g = load_var(CELLS_DIR / "genes.mat")
    df = pd.DataFrame({"gene": to_str(g[:, 0]), "codebook": to_str(g[:, 1])})
    keep = ~df.gene.str.startswith("unused")
    if keep.sum() != 109:
        raise ValueError(f"Expected 109 real genes, got {keep.sum()}")
    return df, keep.to_numpy()


def export_cohort(genes, keep):
    pn = struct_to_dict(load_var(COHORT_FILE, "pn"))
    meta = struct_to_dict(load_var(COHORT_FILE, "meta"))
    uid = to_str(pn["uid"])
    n = len(uid)
    sub_names, clust_names = to_str(pn["subclass_names"]), to_str(pn["clust_names"])

    obs = pd.DataFrame(index=pd.Index(uid, name="uid"))
    obs["brain"] = pd.Categorical(to_str(pn["brain"]))
    obs["cell_row"] = vec(pn["cell_row"]).astype(int)  # 1-based row in cells
    obs["slice"] = vec(pn["slice"]).astype(int)
    obs["subclass"] = labels(pn["subclass_idx"], sub_names)
    obs["clust"] = labels(pn["clust_idx"], clust_names)
    obs["subclass_idx"] = vec(pn["subclass_idx"]).astype(int)
    obs["clust_idx"] = vec(pn["clust_idx"]).astype(int)
    obs[CCF_COLS] = rows(pn["CCF"], n, 3)
    obs[SL_COLS] = rows(pn["CCF_streamlines"], n, 3)
    obs["soma_depth"] = vec(pn["soma_depth"])
    for k in ["tx_hq", "verified_isbc", "nm1_qc_pass", "contra_medial_any", "contra_medial_gm"]:
        obs[k] = vec(pn[k]).astype(bool)
    for k in ["n_rolonies", "nonvisp_count", "nslice_nonvisp", "maxfrac_nonvisp", "nm1_n_total", "nm1_n_h1",
              "nm1_n_uniq", "nm1_frac", "nm1_uniq_ratio", "n_contra", "n_contra_gm", "frac_contra",
              "n_contra_slices", "n_contra_slices_gm", "max_ml_past_midline_um", "proj_inj_idx"]:
        obs[k] = vec(pn[k]).astype(float)
    for k in ["proj_has_itproj", "proj_has_etproj", "proj_has_ctproj"]:
        obs[k] = vec(sp.csr_matrix(pn[k]).toarray()).astype(bool)
    for k in ["proj_lat_score", "proj_lat_entropy"]:
        obs[k] = vec(sp.csr_matrix(pn[k]).toarray())  # sparse in source: 0 = not computed

    X = sp.csr_matrix(pn["expmat"], dtype=np.float32)[:, keep]
    adata = ad.AnnData(X=X, obs=obs, var=genes[keep].set_index("gene"))
    adata.obsm["proj_area"] = sp.csr_matrix(pn["proj_mat"], dtype=np.float32)
    adata.obsm["proj_parent"] = sp.csr_matrix(pn["proj_matparent"], dtype=np.float32)
    adata.uns["proj_area_names"] = list(to_str(pn["proj_area_names"]))
    adata.uns["proj_parent_names"] = list(to_str(pn["proj_parent_names"]))
    adata.uns["subclass_names"] = list(sub_names)
    adata.uns["clust_names"] = list(clust_names)
    adata.uns["qc"] = {"MIN_NONVISP": float(vec(meta["MIN_NONVISP"])[0]),
                       "MIN_SLICES": float(vec(meta["MIN_SLICES"])[0]),
                       "MAX_SLICE_FRAC": float(vec(meta["MAX_SLICE_FRAC"])[0]),
                       "excluded_parents": list(to_str(meta["excluded_parents"])),
                       "nm1_rule": str(to_str(struct_to_dict(meta["nm1_qc"])["rule"])[0])}
    adata.uns["source"] = "Majeed et al. 2026, Synapse syn77214049, proj_neurons_cohort.mat (pn, all 1,512 rows)"
    for k in ["proj_area", "proj_parent"]:
        if adata.obsm[k].shape[1] != len(adata.uns[f"{k}_names"]):
            raise ValueError(f"{k} columns != names")
    adata.write_h5ad(COHORT_H5AD, compression="gzip")
    print(f"cohort: {adata.shape} -> {COHORT_H5AD}", flush=True)

    tabs = vec(pn["rolonies"])
    if len(tabs) != n:
        raise ValueError(f"rolonies has {len(tabs)} tables for {n} neurons")
    rol = pd.concat([t.assign(uid=u) for t, u in zip(tabs, uid)], ignore_index=True)
    rol.to_csv(ROLONIES_CSV, index=False)
    print(f"rolonies: {rol.shape} -> {ROLONIES_CSV}", flush=True)


def export_cells(genes, keep):
    L = lambda k: load_var(CELLS_DIR / f"{k}.mat")
    uid = to_str(L("uid"))
    n = len(uid)
    print(f"cells: {n:,}", flush=True)
    obs = pd.DataFrame(index=pd.Index(uid, name="uid"))
    batch_brain = to_str(L("brain_name"))
    obs["brain"] = pd.Categorical([b.split("_")[0] for b in batch_brain])
    obs["brain_batch"] = pd.Categorical(batch_brain)
    obs["slice"] = vec(L("slice")).astype(np.int16)
    obs[CCF_COLS] = rows(L("CCF"), n, 3).astype(np.float32)
    obs[SL_COLS] = rows(L("CCF_streamlines"), n, 3).astype(np.float32)
    obs["soma_depth"] = vec(L("soma_depth")).astype(np.float32)
    obs["ccf_ano"] = vec(L("CCFano")).astype(np.int64)
    obs["region"] = pd.Categorical(to_str(L("CCFname")))
    obs["region_parent"] = pd.Categorical(to_str(L("CCFparentname")))
    sub_names, clust_names = to_str(L("subclass_names")), to_str(L("clust_names"))
    obs["subclass"] = labels(L("subclass_idx"), sub_names)
    obs["clust"] = labels(L("clust_idx"), clust_names)
    for k in ["tx_hq", "is_barcoded", "verified_isbc", "in_cohort"]:
        obs[k] = vec(L(k)).astype(bool)
    cr = vec(L("cohort_row"))
    obs["cohort_row"] = pd.array(np.where(np.isnan(cr), pd.NA, cr), dtype="Int32")  # 1-based row in cohort.h5ad

    X = sp.csr_matrix(L("expmat"), dtype=np.float32)[:, keep]
    if X.shape != (n, keep.sum()):
        raise ValueError(f"expmat {X.shape} != ({n}, {keep.sum()})")
    adata = ad.AnnData(X=X, obs=obs, var=genes[keep].set_index("gene"))
    adata.uns["subclass_names"] = list(sub_names)
    adata.uns["clust_names"] = list(clust_names)
    adata.uns["source"] = "Majeed et al. 2026, Synapse syn77214049, cc_cells_all_canon/ (plain = inferred taxonomy)"
    adata.write_h5ad(CELLS_H5AD, compression="gzip")
    print(f"cells: {adata.shape} -> {CELLS_H5AD}", flush=True)


def export_small():
    T = load_var(PSEUDOTIME_FILE, "T")
    T.to_csv(PSEUDOTIME_CSV, index=False)
    print(f"pseudotime: {T.shape} -> {PSEUDOTIME_CSV}", flush=True)
    for files, out in [(REF_FILES, REF_OUT), (ABC_FILES, ABC_OUT), (DOC_FILES, DOC_OUT)]:
        out.mkdir(exist_ok=True)
        for f in files:
            if not f.exists():
                raise FileNotFoundError(f)
            shutil.copy2(f, out / f.name)
        print(f"copied {len(files)} files -> {out}", flush=True)


def main():
    if not MAJEED26_DATA_DIR.exists():
        raise FileNotFoundError(f"{MAJEED26_DATA_DIR} missing; download syn77214049 and unzip scripts.zip")
    CORE_DIR.mkdir(parents=True, exist_ok=True)
    genes, keep = gene_table()
    export_cohort(genes, keep)
    export_small()
    export_cells(genes, keep)


if __name__ == "__main__":
    main()
