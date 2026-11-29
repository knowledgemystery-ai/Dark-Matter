"""Number/energy-conserving reference projection for positive pair events."""
import numpy as np


def bracket_weights(energy, shell_mean):
    """Return adjacent indices and both direct weights; refuse extrapolation."""
    x, e = np.asarray(energy, float), np.asarray(shell_mean, float)
    if (e.ndim != 1 or e.size < 2 or not np.all(np.isfinite(e))
            or np.any(e < 0) or not np.all(e[1:] > e[:-1])
            or not np.all(np.isfinite(x))):
        raise ValueError("need finite, nonnegative, strictly increasing shell energy means")
    if np.any(x < e[0]) or np.any(x > e[-1]):
        raise ValueError("event outside the shell-mean energy support")
    j = np.clip(np.searchsorted(e, x, side="right"), 1, e.size-1)
    i = j-1
    span = e[j]-e[i]
    # A small positive lower-node weight must not be computed as 1-wr.
    return i, j, (e[j]-x)/span, (x-e[i])/span


def bracket_energy(energy, shell_mean):
    """Compatibility API: return indices and high weight only.

    Use bracket_weights for relative accuracy of both endpoint arms.
    """
    i, j, _, wr = bracket_weights(energy, shell_mean)
    return i, j, wr


def deposit(energy, shell_mean):
    """Deposit one count per event; caller must separately handle Pauli limits."""
    i, j, wl, wr = bracket_weights(energy, shell_mean)
    n = len(shell_mean)
    return np.bincount(i, weights=wl, minlength=n)+np.bincount(j, weights=wr, minlength=n)
