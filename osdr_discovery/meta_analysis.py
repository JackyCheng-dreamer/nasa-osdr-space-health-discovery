"""DerSimonian-Laird random-effects cross-mission meta-analysis & Benjamini-Hochberg FDR control.

Hardened against bool-as-float coercion, extreme tiny-variance overflow (scaled weights),
and destructive q-value rounding.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List


@dataclass(frozen=True)
class StudyEffect:
    study_id: str
    effect: float
    variance: float


def _is_finite_real(val: object) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val))


def _norm_two_sided_p(z: float) -> float:
    return math.erfc(abs(float(z)) / math.sqrt(2.0))


def dersimonian_laird_meta(effects: List[StudyEffect]) -> Dict[str, float]:
    """Compute random-effects pooled effect, 95% CI, tau^2, Q, I^2, SE, z, and two-sided p-value."""
    if not effects:
        raise ValueError("At least one study effect is required")
    for e in effects:
        if not _is_finite_real(e.effect) or not _is_finite_real(e.variance) or float(e.variance) <= 0.0:
            raise ValueError(f"Invalid effect/variance in study {e.study_id}")

    k = len(effects)
    if k == 1:
        mu = float(effects[0].effect)
        se = math.sqrt(float(effects[0].variance))
        z = mu / se
        return {
            "k": 1.0,
            "pooled_effect": mu,
            "se": se,
            "ci_low_95": mu - 1.959963984540054 * se,
            "ci_high_95": mu + 1.959963984540054 * se,
            "tau2": 0.0,
            "q_stat": 0.0,
            "i2_pct": 0.0,
            "z_score": z,
            "p_value": _norm_two_sided_p(z),
        }

    # Scale inverse-variance weights by min variance to prevent w*w overflow for tiny variances
    min_var = min(float(e.variance) for e in effects)
    w_scaled = [min_var / float(e.variance) for e in effects]
    sum_ws = sum(w_scaled)
    mu_fe = sum(ws * float(e.effect) for ws, e in zip(w_scaled, effects)) / sum_ws
    q = sum((ws / min_var) * ((float(e.effect) - mu_fe) ** 2) for ws, e in zip(w_scaled, effects))
    c_scaled = sum_ws - (sum(ws * ws for ws in w_scaled) / sum_ws)
    tau2 = max(0.0, ((q - (k - 1)) * min_var) / c_scaled) if c_scaled > 0.0 else 0.0
    i2 = max(0.0, ((q - (k - 1)) / q) * 100.0) if q > (k - 1) and q > 0.0 else 0.0

    # Random-effects weights scaled by (min_var + tau2) for full numerical stability
    scale_re = min_var + tau2
    w_re_s = [scale_re / (float(e.variance) + tau2) for e in effects]
    sum_w_re_s = sum(w_re_s)
    mu_re = sum(w * float(e.effect) for w, e in zip(w_re_s, effects)) / sum_w_re_s
    se_re = math.sqrt(scale_re / sum_w_re_s)
    z_re = mu_re / se_re
    return {
        "k": float(k),
        "pooled_effect": mu_re,
        "se": se_re,
        "ci_low_95": mu_re - 1.959963984540054 * se_re,
        "ci_high_95": mu_re + 1.959963984540054 * se_re,
        "tau2": tau2,
        "q_stat": q,
        "i2_pct": i2,
        "z_score": z_re,
        "p_value": _norm_two_sided_p(z_re),
    }


def benjamini_hochberg_fdr(p_values: List[float]) -> List[float]:
    """Return step-up monotone Benjamini-Hochberg adjusted q-values (full float64 precision)."""
    m = len(p_values)
    if m == 0:
        return []
    for p in p_values:
        if not _is_finite_real(p) or not (0.0 <= float(p) <= 1.0):
            raise ValueError(f"Invalid p-value: {p!r}")
    vals = [float(p) for p in p_values]
    order = sorted(range(m), key=lambda i: vals[i])
    q_sorted = [0.0] * m
    prev_min = 1.0
    for rev_i in range(m - 1, -1, -1):
        rank = rev_i + 1
        val = (vals[order[rev_i]] * m) / rank
        prev_min = min(prev_min, val)
        q_sorted[rev_i] = min(1.0, prev_min)
    out = [0.0] * m
    for pos, orig_idx in enumerate(order):
        out[orig_idx] = q_sorted[pos]
    return out
