"""S3 direction robustness: the two-coefficient initial-condition response and
the ratio at which its direction flips.

WHAT S3 ASKS
============
The plan's claim (S3) is that the day-182 peat response's DIRECTION -- enriched
above the horizon's own background, or depleted below it -- may depend on the
initial-condition ratio ``R = C0*/C_b``, and that the two LAND editions (the
adopted site values and the current-edition backgrounds) must therefore never be
pooled. At a fixed parameter point the transport is linear in the initial
condition (verified to printed precision in P1b2, four control runs), so the
depth-mean measured at t = 182 d is EXACTLY affine in ``R``:

    P(R) = f_s * R + f_b                                    [percent of background]

with f_s, f_b two per-metal constants at that point. The direction flips where
P(R) = the background line (100 %); :func:`crossing_ratio` returns that ratio.

WHAT IS HERE, AND WHAT IS NOT
=============================
This module is only the arithmetic: a two-parameter weighted least squares over
the four control runs (with the runs' own floors as the stated uncertainties),
the propagation to f_s, f_b and to the crossing ratio, and the classification of
whether the crossing can be resolved. The record-level work -- which runs, which
floors, which editions -- lives in ``scripts/ens_analyse.py``; nothing here reads
a file or knows a metal.

THE UNCERTAINTY CONVENTION (an adopted choice, stated everywhere it is used)
===========================================================================
The four runs' floors are RESOLUTION LIMITS, not statistical errors: a run cannot
resolve a day-182 pct below its own mass-balance floor, and (P1b2 finding F1) the
printed 4-significant-digit outputs add a quantisation term that must be counted
with it. The fit therefore takes each measurement's uncertainty as the COMBINED
floor (mass-balance + print, the P1b2 amended criterion) and treats it as a
1-sigma bound. The propagated errors on f_s, f_b and on the crossing ratio are
statements UNDER THAT CONVENTION, and the caller records the convention beside
every number. A crossing is called resolved only when it is further than 1 sigma
from the reference ratio it is compared with.
"""

from __future__ import annotations

import math
import typing as t

import numpy as np

#: The background line the crossing is defined against, in percent.
TARGET_PCT = 100.0

#: Ratios: resolved only when |R* - reference| > this many sigmas.
RESOLUTION_SIGMA = 1.0


def weighted_linear_fit(design, values, sigmas) -> dict:
    """Two-parameter weighted least squares, no intercept term beyond the design.

    Parameters
    ----------
    design : array, shape (n, 2)
        One row per measurement, e.g. ``(C0*, C_b)``.
    values : array, shape (n,)
        Measured quantity (here the day-182 peat depth-mean concentration).
    sigmas : array, shape (n,)
        Stated 1-sigma uncertainty per measurement; must be positive.

    Returns
    -------
    dict
        ``coeffs`` (length 2), ``cov`` (2x2, the inverse normal matrix -- the
        sigmas ARE the stated errors, so no residual-variance rescaling is
        applied), ``residual_sigma`` (per-run residual in units of its sigma),
        ``cond`` (condition number of the weighted normal matrix, reported so a
        caller can see the two control geometries are not degenerate).

    Raises
    ------
    ValueError
        On shape mismatch, a non-positive sigma, or a singular design.
    """
    X = np.asarray(design, dtype=float)
    y = np.asarray(values, dtype=float)
    s = np.asarray(sigmas, dtype=float)
    if X.ndim != 2 or X.shape[1] != 2:
        raise ValueError(f"design must be (n, 2), got {X.shape}")
    if y.shape != (X.shape[0],) or s.shape != (X.shape[0],):
        raise ValueError(
            f"values/sigmas must be (n,), got {y.shape} and {s.shape}")
    if np.any(s <= 0.0) or not np.all(np.isfinite(s)):
        raise ValueError(f"sigmas must be positive and finite, got {s!r}")
    if not np.all(np.isfinite(X)) or not np.all(np.isfinite(y)):
        raise ValueError("design and values must be finite")
    W = np.diag(1.0 / s ** 2)
    normal = X.T @ W @ X
    try:
        cov = np.linalg.inv(normal)
    except np.linalg.LinAlgError as exc:                      # pragma: no cover
        raise ValueError(
            "the design is singular: the two control geometries do not span "
            "the (C0*, Cb) plane") from exc
    coeffs = cov @ (X.T @ W @ y)
    return dict(coeffs=coeffs, cov=cov,
                residual_sigma=(y - X @ coeffs) / s,
                cond=float(np.linalg.cond(normal)), n=int(X.shape[0]))


def print_half_quantum(value: float, significant: int = 4) -> float:
    """Half a unit in the last printed significant digit.

    The engine writes the concentration columns as normalised 4-significant-digit
    numbers (``e12.4``; P1b2 finding F1, ``engine/src/OUTPUT.FOR:922``), so a
    stored value cannot be resolved finer than half a unit in its 4th
    significant digit. Returns 0.0 for a non-positive value (no print scale).
    """
    value = float(value)
    if value <= 0.0 or not math.isfinite(value):
        return 0.0
    return 0.5 * 10.0 ** (math.floor(math.log10(value)) - (int(significant) - 1))


def crossing_ratio(f_s: float, f_b: float, target: float = TARGET_PCT
                   ) -> t.Optional[float]:
    """Ratio ``R*`` at which ``f_s * R + f_b`` equals ``target``.

    ``None`` when ``f_s`` is exactly zero: a flat line never crosses, and
    returning infinity would dress an undefined quantity as a number.
    """
    f_s = float(f_s)
    if f_s == 0.0:
        return None
    return (float(target) - float(f_b)) / f_s


def crossing_sigma(f_s: float, f_b: float, sigma_f_s: float, sigma_f_b: float,
                   cov: float, target: float = TARGET_PCT
                   ) -> t.Optional[float]:
    """1-sigma uncertainty of :func:`crossing_ratio`, first-order propagation.

    ``R* = (target - f_b)/f_s`` has ``dR*/df_b = -1/f_s`` and
    ``dR*/df_s = -R*/f_s``; with ``Sigma`` the 2x2 covariance of ``(f_s, f_b)``,

        sigma_R*^2 = (1/f_s)^2 * [1, R*] Sigma [1, R*]^T .

    Returns ``None`` for ``f_s == 0`` (the ratio is undefined), and
    ``inf`` when the slope is so small relative to the requested precision that
    the interval covers every ratio.
    """
    f_s = float(f_s)
    if f_s == 0.0:
        return None
    r = crossing_ratio(f_s, f_b, target)
    # Jacobian in the (f_b, f_s) order the covariance block is stated in.
    j = np.array([-1.0 / f_s, -r / f_s])
    sigma_fb2, sigma_fs2 = float(sigma_f_b) ** 2, float(sigma_f_s) ** 2
    var = float(j @ np.array([[sigma_fb2, float(cov)],
                              [float(cov), sigma_fs2]]) @ j)
    if var <= 0.0 or not math.isfinite(var):
        return None
    return math.sqrt(var)


def classify_crossing(ratio: t.Optional[float], sigma: t.Optional[float],
                      f_s: float, sigma_f_s: float,
                      reference: float = 1.0,
                      envelope_range: t.Optional[t.Tuple[float, float]] = None
                      ) -> dict:
    """Whether the crossing is usable, and where it sits relative to a reference.

    Parameters
    ----------
    ratio, sigma : float or None
        Outputs of :func:`crossing_ratio` / :func:`crossing_sigma`.
    f_s, sigma_f_s : float
        The fitted slope and its 1-sigma uncertainty. The slope must be
        distinguishable from zero, otherwise the crossing -- however far away
        the division puts it -- is not a usable number.
    reference : float, default 1.0
        The ratio the crossing is compared with (the S3 reference: sludge
        source equal to background).
    envelope_range : (lo, hi), optional
        The sampled ratio range; when given, whether the crossing lies inside.

    Returns
    -------
    dict
        ``status`` one of ``"degenerate_slope"`` (slope not distinguishable
        from zero), ``"unresolved_vs_reference"`` (|R* - reference| <=
        RESOLUTION_SIGMA * sigma), ``"resolved_below_reference"``,
        ``"resolved_above_reference"``; plus ``crossing_inside_envelope_range``
        (None when no range was given) and a one-sentence ``note``.
    """
    if ratio is None or sigma is None or not math.isfinite(sigma) \
            or abs(f_s) <= RESOLUTION_SIGMA * float(sigma_f_s):
        inside = None
        if ratio is not None and envelope_range is not None:
            inside = bool(envelope_range[0] <= ratio <= envelope_range[1])
        return dict(
            status="degenerate_slope",
            crossing_inside_envelope_range=inside,
            note=("the fitted slope is not distinguishable from zero at the "
                  "runs' floors; the crossing ratio is not a usable number and "
                  "the response stays on one side of the background line"),
        )
    if not math.isfinite(ratio):
        return dict(status="unresolved_vs_reference",
                    crossing_inside_envelope_range=None,
                    note="the crossing is at infinity within the precision of "
                         "the fit")
    inside = (None if envelope_range is None
              else bool(envelope_range[0] <= ratio <= envelope_range[1]))
    if abs(ratio - float(reference)) <= RESOLUTION_SIGMA * sigma:
        status = "unresolved_vs_reference"
        note = (f"the crossing sits {abs(ratio - reference):.3g} from the "
                f"reference ratio {reference:g} with a {sigma:.3g} one-sigma "
                "band, so the two cannot be separated at the runs' floors")
    elif ratio < reference:
        status = "resolved_below_reference"
        note = (f"the crossing sits below the reference ratio {reference:g} by "
                f"{abs(ratio - reference) / sigma:.1f} sigma")
    else:
        status = "resolved_above_reference"
        note = (f"the crossing sits above the reference ratio {reference:g} by "
                f"{abs(ratio - reference) / sigma:.1f} sigma")
    return dict(status=status, crossing_inside_envelope_range=inside, note=note)
