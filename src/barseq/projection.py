"""Projection targets: the 18 curated targets of Majeed et al. 2026 and per-neuron target matrices."""
import numpy as np
import pandas as pd

# target -> (level, source names). 'parent' = obsm['proj_parent'] / rolony 'parent';
# 'fine' = obsm['proj_area'] / rolony 'name'.
TARGETS = {
    "VISpor": ("parent", ["VISpor"]), "VISpl": ("parent", ["VISpl"]), "VISli": ("parent", ["VISli"]),
    "VISl": ("parent", ["VISl"]), "VISal": ("parent", ["VISal"]), "VISrl": ("parent", ["VISrl"]),
    "VISa": ("parent", ["VISa"]), "VISam": ("parent", ["VISam"]), "VISpm": ("parent", ["VISpm"]),
    "RSPagl": ("parent", ["RSPagl"]), "RSPd": ("parent", ["RSPd"]), "RSPv": ("parent", ["RSPv"]),
    "SSp-bfd": ("parent", ["SSp-bfd"]), "LGd": ("parent", ["LGd"]),
    "LP": ("fine", ["LP"]), "LD": ("fine", ["LD"]), "RT": ("fine", ["RT"]),
    "SC": ("parent", ["SCs", "SCm"]),
}
TARGET_GROUP = {
    **{t: "Visual HVA" for t in ["VISpor", "VISpl", "VISli", "VISl", "VISal", "VISrl", "VISa", "VISam", "VISpm"]},
    **{t: "RSP" for t in ["RSPagl", "RSPd", "RSPv"]},
    "SSp-bfd": "SSp-bfd", "LGd": "Visual thalamus", "LP": "Visual thalamus", "LD": "Visual thalamus",
    "RT": "RT", "SC": "SC",
}
GROUP_COLORS = {
    "Visual HVA": "#1f77b4", "RSP": "#9467bd", "SSp-bfd": "#17becf", "Visual thalamus": "#d62728",
    "RT": "#ff7f0e", "SC": "#2ca02c", "Other non-VISp": "#7f7f7f", "VISp / unassigned": "#d0d0d0",
}


def target_matrix(adata) -> pd.DataFrame:
    """Neurons x 18 targets, rolony counts, built from obsm['proj_parent'] / obsm['proj_area']."""
    mats = {"parent": (adata.obsm["proj_parent"], list(adata.uns["proj_parent_names"])),
            "fine": (adata.obsm["proj_area"], list(adata.uns["proj_area_names"]))}
    cols = {}
    for t, (level, names) in TARGETS.items():
        m, all_names = mats[level]
        missing = [n for n in names if n not in all_names]
        if missing:
            raise KeyError(f"Target {t}: {missing} not in {level} area names")
        idx = [all_names.index(n) for n in names]
        cols[t] = np.asarray(m[:, idx].sum(axis=1)).ravel()
    df = pd.DataFrame(cols, index=adata.obs_names)
    over = df.sum(axis=1) > adata.obs["nonvisp_count"]
    if over.any():
        raise ValueError(f"{over.sum()} neurons have more target rolonies than nonvisp_count")
    return df


def rolony_target(rol: pd.DataFrame) -> pd.Series:
    """Per-rolony target label (one of TARGETS), or NaN if none."""
    out = pd.Series(np.nan, index=rol.index, dtype=object)
    for t, (level, names) in TARGETS.items():
        col = "parent" if level == "parent" else "name"
        out[rol[col].isin(names)] = t
    return out


def rolony_group(rol: pd.DataFrame) -> pd.Series:
    """Per-rolony display group: target group, 'Other non-VISp', or 'VISp / unassigned'."""
    tgt = rolony_target(rol)
    grp = tgt.map(TARGET_GROUP)
    grp[grp.isna() & rol["is_nonvisp"]] = "Other non-VISp"
    grp[grp.isna()] = "VISp / unassigned"
    return grp
