"""Atlas backdrops: brain/region outlines in CCF views and cortical flatmap borders."""
from functools import lru_cache

import numpy as np
import pandas as pd

from barseq.io import read_nrrd
from barseq.paths import CORE_DIR

ANNOTATION_NRRD = CORE_DIR / "ref" / "annotation_25_2017.nrrd"
FLATMAP_BORDERS = CORE_DIR / "ref" / "flatmap_borders.mat"
STRUCTURE_TREE = CORE_DIR / "ref" / "structure_tree_safe_2017.csv"
UM_PER_VOX = 25.0
MIDLINE_LR = 228  # voxel

# view -> (horizontal axis, vertical axis, axis projected away); axes index [ap, dv, lr]
VIEWS = {"dorsal": ("lr", "ap", "dv"), "sagittal": ("ap", "dv", "lr"), "coronal": ("lr", "dv", "ap")}
AXIS = {"ap": 0, "dv": 1, "lr": 2}


@lru_cache(maxsize=1)
def annotation() -> np.ndarray:
    """CCFv3 25 um annotation, indexed [ap, dv, lr]."""
    ann = read_nrrd(ANNOTATION_NRRD)
    if ann.shape != (528, 320, 456):
        raise ValueError(f"Unexpected annotation shape {ann.shape}")
    return ann


@lru_cache(maxsize=None)
def structure_ids(acronym: str) -> tuple:
    """All structure ids at or below `acronym` in the CCF tree."""
    st = pd.read_csv(STRUCTURE_TREE)
    row = st[st.acronym == acronym]
    if len(row) != 1:
        raise KeyError(f"Acronym {acronym} not found uniquely in structure tree")
    sid = int(row.id.iloc[0])
    return tuple(st.id[st.structure_id_path.str.contains(f"/{sid}/")].astype(int))


@lru_cache(maxsize=None)
def projected_mask(view: str, acronym: str = "root", left_only: bool = False) -> np.ndarray:
    """2D max-projection of a structure mask for a view; returned as [vertical, horizontal]."""
    ann = annotation()
    mask = ann > 0 if acronym == "root" else np.isin(ann, structure_ids(acronym))
    if left_only:
        mask = mask.copy()
        mask[:, :, MIDLINE_LR:] = False
    h, v, away = VIEWS[view]
    m2 = mask.any(axis=AXIS[away])  # remaining axes keep [ap, dv, lr] order minus `away`
    rem = [a for a in ("ap", "dv", "lr") if a != away]
    return m2 if rem == [v, h] else m2.T


def draw_outline(ax, view, acronym="root", left_only=False, **kw):
    """Contour of a projected structure mask, in mm."""
    m = projected_mask(view, acronym, left_only).astype(float)
    mm = UM_PER_VOX / 1000
    ys, xs = np.arange(m.shape[0]) * mm, np.arange(m.shape[1]) * mm
    ax.contour(xs, ys, m, levels=[0.5], **{"colors": "0.6", "linewidths": 0.6, **kw})


def setup_view(ax, view):
    h, v, _ = VIEWS[view]
    ax.set_aspect("equal")
    ax.invert_yaxis()  # ap: anterior (0) at top; dv: dorsal (0) at top
    ax.set_xlabel(f"{h.upper()} (mm)")
    ax.set_ylabel(f"{v.upper()} (mm)")
    ax.set_title(view, fontsize=9)


def view_xy(df: pd.DataFrame, view: str, prefix: str = "ccf_"):
    """Horizontal/vertical coordinates (mm) for points with ccf_ap/dv/lr columns."""
    h, v, _ = VIEWS[view]
    mm = UM_PER_VOX / 1000
    return df[f"{prefix}{h}"].to_numpy() * mm, df[f"{prefix}{v}"].to_numpy() * mm


@lru_cache(maxsize=1)
def flatmap_borders() -> np.ndarray:
    """Boolean border image, indexed [sl_x, sl_y].

    The .mat is stored [sl_y, sl_x]: transposed, 100% of border pixels lie within 3 px of a label edge
    of flatmap_butterfly.nrrd (indexed [sl_x, sl_y]; cohort somata fall in one area = VISp); untransposed, 11%.
    """
    from matio import load_from_mat

    b = load_from_mat(str(FLATMAP_BORDERS))["flatmap_borders"]
    if b.shape != (1360, 1360):
        raise ValueError(f"Unexpected flatmap_borders shape {b.shape}")
    return np.asarray(b, dtype=bool).T


def draw_flatmap(ax, xlim=None, ylim=None):
    """Area borders on the cortical flatmap; axes = (sl_x horizontal, sl_y vertical)."""
    b = flatmap_borders()  # [sl_x, sl_y] -> imshow wants [row = sl_y, col = sl_x]
    ax.imshow(np.ma.masked_where(~b.T, b.T), cmap="Greys", vmin=0, vmax=2, origin="upper",
              extent=(-0.5, b.shape[0] - 0.5, b.shape[1] - 0.5, -0.5), interpolation="nearest", zorder=1)
    ax.set_aspect("equal")
    if xlim is not None:
        ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(ylim[1], ylim[0])
    ax.set_xlabel("flatmap x")
    ax.set_ylabel("flatmap y")
    ax.set_title("cortical flatmap", fontsize=9)


FLATMAP_LABELS = CORE_DIR / "ref" / "flatmap_butterfly.nrrd"


@lru_cache(maxsize=1)
def flatmap_label_image() -> np.ndarray:
    """Flatmap area label image, indexed [sl_x, sl_y] (label values are not CCF ids)."""
    return read_nrrd(FLATMAP_LABELS)


def flatmap_area_names(rol: pd.DataFrame, min_n: int = 10, min_purity: float = 0.6) -> pd.DataFrame:
    """Name flatmap areas from data: the dominant rolony 'parent' among rolonies inside each area.

    Returns one row per named area: label, name, n, purity, cx, cy (area centroid in sl_x/sl_y).
    """
    fm = flatmap_label_image()
    r = rol.dropna(subset=["sl_x", "sl_y"])
    xi, yi = r.sl_x.round().astype(int), r.sl_y.round().astype(int)
    inside = (xi >= 0) & (yi >= 0) & (xi < fm.shape[0]) & (yi < fm.shape[1])
    r = r[inside].assign(label=fm[xi[inside], yi[inside]])
    r = r[r.label > 0]
    rows = []
    for lab, g in r.groupby("label"):
        vc = g.parent.value_counts()
        purity = vc.iloc[0] / len(g)
        if len(g) >= min_n and purity >= min_purity:
            px, py = np.nonzero(fm == lab)
            rows.append({"label": lab, "name": vc.index[0], "n": len(g), "purity": purity,
                         "cx": px.mean(), "cy": py.mean()})
    return pd.DataFrame(rows)


def draw_flatmap_names(ax, names: pd.DataFrame):
    for _, a in names.iterrows():
        ax.text(a.cx, a.cy, a["name"], fontsize=6, color="0.35", ha="center", va="center", zorder=1.5, clip_on=True)
