"""Weighted astrometric least squares without squaring the condition number."""
import numpy as np


def weighted_fit(design, y, weights):
    a = np.asarray(design, dtype=float)
    y, w = np.asarray(y, dtype=float), np.asarray(weights, dtype=float)
    if not (np.isfinite(a).all() and np.isfinite(y).all() and np.isfinite(w).all() and (w >= 0).all()):
        raise ValueError("Invalid astrometric inputs")
    root = np.sqrt(w)
    aw = a * root[:, None]
    params, _, rank, _ = np.linalg.lstsq(aw, y * root, rcond=None)
    if rank < a.shape[1]:
        raise np.linalg.LinAlgError("Rank-deficient astrometric design")
    residual = y - np.einsum("ij,j->i", a, params)
    if not np.isfinite(residual).all():
        raise FloatingPointError("Nonfinite astrometric fit")
    return params, residual
