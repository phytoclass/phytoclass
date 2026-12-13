"""Built-in data and the input checks shared with the R package."""
from importlib import resources

import numpy as np
import pandas as pd

DV_NAMES = ("dvchl", "dvchla", "dv_chla")


def _read(name, index=True):
    with resources.files("phytoclass").joinpath("data", name).open("r") as fh:
        return pd.read_csv(fh, index_col=0 if index else None)


def load_Fm():
    """Default occurrence matrix (classes x pigments)."""
    return _read("Fm.csv")


def load_Fp():
    """Occurrence matrix with Prochlorococcus and DV chlorophyll a."""
    return _read("Fp.csv")


def load_Sm():
    """Example sample matrix."""
    return _read("Sm.csv", index=False)


def load_Sp():
    """Example sample matrix with DV chlorophyll a."""
    return _read("Sp.csv", index=False)


def load_min_max():
    """Default min/max pigment ratio bounds (Class, Pig_Abbrev, min, max)."""
    return _read("min_max.csv", index=False)


def _as_frame(x, what):
    if isinstance(x, pd.DataFrame):
        return x
    raise TypeError(f"{what} must be a pandas DataFrame with pigment column names.")


def numeric_columns(S):
    S = _as_frame(S, "S")
    return S.loc[:, [c for c in S.columns if pd.api.types.is_numeric_dtype(S[c])]]


def matrix_checks(S, Fmat, keep_pigments=None):
    """Port of Matrix_checks(): drop unused pigments and unsupported classes.

    As in the R package from 3.0.0, major pigments are marked with a 2 in the F
    matrix: a class is dropped when one of its major pigments is missing from S.
    Returns (S, Fmat) as DataFrames, with Fmat as 0/1.
    """
    S = numeric_columns(S)
    F_og = _as_frame(Fmat, "Fmat")
    F = (F_og > 0).astype(float)
    f = F.loc[F.sum(axis=1) > 1]
    f = f.loc[:, F.sum(axis=0) > 0]
    common = [c for c in f.columns if c in S.columns]
    s = S[common]
    f = f[common]
    present = (s != 0).sum(axis=0) / len(s)
    keep = [c for c in present.index if present[c] > 0.01 or (keep_pigments and c in keep_pigments)]
    s = s[keep]
    f = f[keep]
    major = [(cls, pig) for cls in F_og.index for pig in F_og.columns if F_og.loc[cls, pig] == 2]
    for phyto, pigment in major:
        if pigment not in s.columns and phyto in f.index:
            f = f.drop(index=phyto)
    f = f.loc[f.sum(axis=1) > 1]
    empty = f.columns[f.sum(axis=0) == 0]
    if len(empty):
        f = f.drop(columns=empty)
        s = s.drop(columns=empty)
    return s, f


def default_min_max(min_max, Fmat):
    """Lower and upper ratio bounds for each non-zero entry of Fmat."""
    tab = pd.DataFrame(min_max).iloc[:, :4]
    tab.columns = ["Class", "Pigment", "min", "max"]
    if tab.duplicated(["Class", "Pigment"]).any():
        raise ValueError("The bounds table needs unique class/pigment pairs.")
    lookup = {(c, p): (lo, hi) for c, p, lo, hi in tab.itertuples(index=False)}
    lower = np.zeros(Fmat.shape)
    upper = np.zeros(Fmat.shape)
    missing = []
    for i, cls in enumerate(Fmat.index):
        for j, pig in enumerate(Fmat.columns):
            if Fmat.iat[i, j] > 0:
                if (cls, pig) not in lookup:
                    missing.append(f"{cls:<20} : {pig}")
                    continue
                lower[i, j], upper[i, j] = lookup[(cls, pig)]
    if missing:
        raise ValueError("Your F matrix includes taxa-pigment pairs missing from the bounds "
                         "table:\n" + "\n".join(missing))
    return lower, upper


def bounded_weights(S, weight_upper_bound=30):
    """Port of Bounded_weights(): inverse column means, capped, last column 1."""
    w = 1 / np.asarray(S, dtype=float).mean(axis=0)
    w = np.minimum(w, weight_upper_bound)
    w[-1] = 1
    return w


def pigment_panel(S, Fmat, fmat_missing, user_defined_min_max, check, total_includes_dv,
                  weights):
    """Shared input checks, panel selection, ratio bounds and default weights."""
    S = numeric_columns(S).copy()
    Fmat = _as_frame(Fmat, "Fmat").copy()
    dv_cols = [c for c in S.columns if c.lower() in DV_NAMES]
    if fmat_missing and dv_cols:
        Fmat = load_Fp()
        if len(dv_cols) != 1:
            raise ValueError("Ambiguous DV chlorophyll columns.")
        S = S.rename(columns={dv_cols[0]: "Dvchla"})
    for m in (S, Fmat):
        v = m.to_numpy(dtype=float)
        if v.size == 0 or not np.all(np.isfinite(v)) or np.any(v < 0) or \
                m.columns.duplicated().any():
            raise ValueError("Provide finite, nonnegative matrices with unique pigment names.")
    if Fmat.index.duplicated().any():
        raise ValueError("Fmat needs unique class names.")
    if check:
        S, Fmat = matrix_checks(S, Fmat)
    pigments = list(Fmat.columns)
    if not all(p in S.columns for p in pigments):
        raise ValueError("S is missing pigments in Fmat.")
    S = S[pigments]
    tab = load_min_max() if user_defined_min_max is None else user_defined_min_max
    active = Fmat.to_numpy() > 0
    if not active.any() or np.any(active.sum(axis=1) == 0):
        raise ValueError("Each class needs a pigment.")
    lower, upper = default_min_max(tab, Fmat)
    if np.any(lower < 0) or np.any(upper < lower):
        raise ValueError("Invalid pigment ratio bounds.")
    low = [p.lower() for p in pigments]
    dv = [i for i, p in enumerate(low) if p in DV_NAMES]
    total = [i for i, p in enumerate(low) if p == "tchla"]
    if len(dv) > 1 or len(total) > 1:
        raise ValueError("Ambiguous chlorophyll columns.")
    if dv and total and total_includes_dv:
        carriers = (lower[:, dv[0]] == 1) & (upper[:, dv[0]] == 1)
        lower[carriers, total[0]] = upper[carriers, total[0]] = 1
    if np.any(((lower == upper) & (lower > 0)).sum(axis=1) == 0):
        raise ValueError("Each class needs a fixed positive reference ratio to define its scale.")
    if weights is None:
        weights = np.minimum(1 / S.to_numpy(dtype=float).mean(axis=0), 30)
        weights[total[0] if total else len(weights) - 1] = 1
    elif isinstance(weights, (pd.Series, dict)):
        weights = pd.Series(weights)
        if not all(p in weights.index for p in pigments):
            raise ValueError("Named weights must cover each retained pigment.")
        weights = weights[pigments].to_numpy(dtype=float)
    weights = np.asarray(weights, dtype=float)
    if weights.shape != (len(pigments),) or not np.all(np.isfinite(weights)) or \
            np.any(weights <= 0):
        raise ValueError("Invalid residual weights.")
    return dict(S=S, Fmat=Fmat, lower=lower, upper=upper, weights=weights)
