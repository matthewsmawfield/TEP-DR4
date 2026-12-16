"""Design-aware bootstrap utilities for the stratified DR4 validation sample."""

import numpy as np
import pandas as pd


def design_aware_resample(frame, rng, stratum_column="stratum"):
    """Bootstrap a DataFrame within fixed-size inverse-probability strata.

    The stratified validation draw fixed the number of selected systems in each
    separation stratum. Resampling within those strata represents that design
    more accurately than an unconstrained multinomial bootstrap. If no stratum
    information is present, this reduces to the ordinary row bootstrap.
    """
    if stratum_column not in frame.columns or frame[stratum_column].nunique(dropna=False) <= 1:
        return frame.iloc[rng.integers(0, len(frame), len(frame))]
    parts = []
    for _, sub in frame.groupby(stratum_column, dropna=False, sort=False):
        parts.append(sub.iloc[rng.integers(0, len(sub), len(sub))])
    return pd.concat(parts, axis=0)


def design_aware_indices(labels, rng):
    """Return bootstrap array indices preserving fixed stratum proportions."""
    labels = np.asarray(labels)
    if len(labels) == 0:
        return np.array([], dtype=int)
    if str(pd.Series(labels).nunique(dropna=False)) == "1":
        return rng.integers(0, len(labels), len(labels))
    unique = pd.unique(pd.Series(labels))
    if len(unique) <= 1:
        return rng.integers(0, len(labels), len(labels))
    parts = []
    for value in unique:
        if pd.isna(value):
            idx = np.flatnonzero(pd.isna(labels))
        else:
            idx = np.flatnonzero(labels == value)
        parts.append(idx[rng.integers(0, len(idx), len(idx))])
    return np.concatenate(parts)
