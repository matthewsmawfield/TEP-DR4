"""Distribution summaries conditional on the observed binary catalogue."""
import numpy as np


def equal_weights(index, n):
    counts = np.bincount(index, minlength=n)
    if (counts == 0).any():
        raise ValueError("A system has no accepted realizations. Increase the draw count.")
    return 1.0 / counts[index]


def quantiles(v, weights, probs):
    order = np.argsort(v)
    w = weights[order]
    return np.interp(probs, (np.cumsum(w) - .5*w) / w.sum(), v[order])


def summarize(v, x2, w, robust=False):
    """Truncation conditions the equal-system mixture a second time on speed."""
    def rms(mask):
        return float(np.sqrt(max(np.average(x2[mask], weights=w[mask]), 0.0)))
    q = quantiles(v, w, [.25, .5, .75, .8, .9, .95])
    out = dict(median=q[1], q80=q[3], q90=q[4], q95=q[5],
               rms_noise_corrected=rms(slice(None)), core=rms(v < 1.5),
               tail=float(np.average(v >= 1.5, weights=w)))
    if robust:
        mu = q[1]
        scale = 1.4826 * quantiles(np.abs(v-mu), w, .5)
        if scale > 1e-10:
            for _ in range(30):
                ww = w * np.minimum(1., 1.345*scale/np.maximum(np.abs(v-mu), 1e-15))
                prev, mu = mu, np.average(v, weights=ww)
                if abs(mu-prev) < 1e-7*scale:
                    break
        mid = (v >= q[0]) & (v <= q[2])
        out.update(huber=mu, iqm=np.average(v[mid],weights=w[mid]), core125=rms(v < 1.25))
    return out


def matrix_summary(draws, noise, robust=False):
    i, j = np.nonzero(np.isfinite(draws))
    v = draws[i,j]
    return summarize(v, v**2-noise[j]**2, equal_weights(j, draws.shape[1]), robust)
