"""The BCM equations. Everything here is dimensionless or in SI units."""

import numpy as np

# Below this |Kn - 1| the closed forms lose digits to cancellation, so the
# Taylor series about Kn = 1 is used. Twenty terms are exact to rounding there.
_SERIES_RADIUS = 0.1
_N = np.arange(20)
_XI_COEFFS = (-1.0) ** _N / ((_N + 1) * (_N + 2))
_DXI_COEFFS = _XI_COEFFS[1:] * _N[1:]


def _as_knudsen(kn):
    kn = np.asarray(kn, dtype=float)
    if np.any(np.isnan(kn)) or np.any(kn < 0):
        raise ValueError("The Knudsen number must be zero or positive.")
    return kn


def xi(kn):
    """Ballistic correction term Xi(Kn), closed form.

    Xi(Kn) = [1 + Kn (ln Kn - 1)] / (Kn - 1)^2

    IJHMT 2022a, Eq. (14); IJHMT 2022b, Eq. (4); APL 2023, Eq. (2).
    Kn = Lambda_0 / L_c. Xi(0) = 1 and Xi(1) = 1/2.
    """
    kn = _as_knudsen(kn)
    d = kn - 1.0
    near = np.abs(d) < _SERIES_RADIUS
    # Placeholders keep the closed form away from its singular points.
    k = np.where(near | (kn == 0) | np.isinf(kn), 2.0, kn)
    out = (1.0 + k * (np.log(k) - 1.0)) / (k - 1.0) ** 2
    out = np.where(near, np.polynomial.polynomial.polyval(np.where(near, d, 0.0), _XI_COEFFS), out)
    out = np.where(kn == 0, 1.0, out)
    out = np.where(np.isinf(kn), 0.0, out)
    return out[()]


def dxi(kn):
    """Derivative dXi/dKn. APL 2023, Eq. (3). Kn must be positive."""
    kn = _as_knudsen(kn)
    if np.any(kn == 0):
        raise ValueError("dXi/dKn diverges at Kn = 0.")
    d = kn - 1.0
    near = np.abs(d) < _SERIES_RADIUS
    k = np.where(near, 2.0, kn)
    out = -((k + 1.0) * np.log(k) - 2.0 * (k - 1.0)) / (k - 1.0) ** 3
    series = np.polynomial.polynomial.polyval(np.where(near, d, 0.0), _DXI_COEFFS)
    return np.where(near, series, out)[()]


def xi_two_lengths(kn1, kn2):
    """Correction term when two suppression functions are multiplied.

    For S(Lambda) = S(0) / [(1 + Lambda/L1)(1 + Lambda/L2)]: the unnumbered
    expression near the end of APL 2023, with Kn_i = Lambda_0 / L_i. It is
    evaluated here in the equivalent form

        [Kn1 Xi(Kn1) - Kn2 Xi(Kn2)] / (Kn1 - Kn2).

    The APL paper finds Matthiessen's rule more reliable than this product;
    use ``geometry.combine`` for that.
    """
    a, b = np.broadcast_arrays(_as_knudsen(kn1), _as_knudsen(kn2))
    if np.any(np.isinf(a)) or np.any(np.isinf(b)):
        raise ValueError("Kn1 and Kn2 must be finite.")
    diff = a - b
    same = np.abs(diff) <= 1e-5 * np.maximum(a, b)
    quotient = (a * xi(a) - b * xi(b)) / np.where(same, 1.0, diff)
    mid = 0.5 * (a + b)
    # Limit Kn1 -> Kn2: the derivative of Kn Xi(Kn), which is 1 at Kn = 0.
    safe = np.where(mid == 0, 1.0, mid)
    limit = np.where(mid == 0, 1.0, xi(safe) + safe * dxi(safe))
    return np.where(same, limit, quotient)[()]


def suppression(mfp, L_c, S0=1.0):
    """Logistic suppression function S(Lambda) = S(0) / (1 + Lambda / L_c).

    IJHMT 2022a, Eq. (11).
    """
    return S0 / (1.0 + np.asarray(mfp, dtype=float) / L_c)


def xi_spectrum(mfp, alpha, L_c):
    """Correction term from a tabulated bulk MFP spectrum, without fitting it.

    Discrete form of kappa_eff = integral of K(Lambda) S(Lambda) dLambda,
    IJHMT 2022a, Eq. (4), with the logistic S of Eq. (11) and S(0) taken out,
    so that kappa_eff = kappa_bulk * S(0) * xi_spectrum(...).

    mfp   : increasing MFP values (m)
    alpha : normalized cumulative conductivity at those values, ending at 1
    L_c   : geometric length (m), scalar or array

    Each step in alpha is placed at the geometric mean of the two MFPs around
    it. The share already present at the first point is placed at that point.
    """
    mfp = np.asarray(mfp, dtype=float)
    alpha = np.asarray(alpha, dtype=float)
    if mfp.ndim != 1 or mfp.shape != alpha.shape or mfp.size < 2:
        raise ValueError("mfp and alpha must be 1-D arrays of the same length.")
    if np.any(mfp <= 0) or np.any(np.diff(mfp) <= 0) or np.any(np.diff(alpha) < 0):
        raise ValueError("mfp must be positive and increasing, and alpha must not decrease.")
    if alpha[0] < 0 or not np.isclose(alpha[-1], 1.0, atol=1e-3):
        raise ValueError("alpha must be normalized: start at or above 0 and end at 1.")
    L_c = np.asarray(L_c, dtype=float)
    if not np.all(L_c > 0):
        raise ValueError("L_c must be positive.")
    weights = np.diff(alpha, prepend=0.0)
    centres = np.concatenate([mfp[:1], np.sqrt(mfp[1:] * mfp[:-1])])
    return (weights / (1.0 + centres / L_c[..., None])).sum(axis=-1)[()]
