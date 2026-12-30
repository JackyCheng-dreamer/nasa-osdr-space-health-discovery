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
    # Separate one anchor weight (1.0) so c_scaled has ZERO precision cancellation at extreme variance ratios
    min_var = min(float(e.variance) for e in effects)
    w_scaled = [min_var / float(e.variance) for e in effects]
    sum_ws = sum(w_scaled)
    mu_fe = sum(ws * float(e.effect) for ws, e in zip(w_scaled, effects)) / sum_ws
    q_scaled = sum(ws * ((float(e.effect) - mu_fe) ** 2) for ws, e in zip(w_scaled, effects))
    anchor_idx = max(range(k), key=lambda i: w_scaled[i])
    w_rest = [ws for idx, ws in enumerate(w_scaled) if idx != anchor_idx]
    rest = sum(w_rest)
    c_scaled = (2.0 * rest + rest * rest - sum(ws * ws for ws in w_rest)) / (1.0 + rest)
    df_scaled = (k - 1) * min_var
    if q_scaled > 0.0:
        q_ratio = q_scaled / min_var
        q = q_ratio if math.isfinite(q_ratio) else float("inf")
    else:
        q = 0.0
    tau2 = max(0.0, (q_scaled - df_scaled) / c_scaled) if (q_scaled > df_scaled and c_scaled > 0.0) else 0.0
    i2 = max(0.0, ((q_scaled - df_scaled) / q_scaled) * 100.0) if (q_scaled > df_scaled and q_scaled > 0.0) else 0.0

    # Random-effects weights scaled by (min_var + tau2) for full numerical stability
    min_vt = min(float(e.variance) + tau2 for e in effects)
    w_re_s = [min_vt / (float(e.variance) + tau2) for e in effects]
    sum_w_re_s = sum(w_re_s)
    mu_re = sum(w * float(e.effect) for w, e in zip(w_re_s, effects)) / sum_w_re_s
    se_re = math.sqrt(min_vt / sum_w_re_s)
    z_re = mu_re / se_re if se_re > 0.0 else (0.0 if mu_re == 0.0 else math.copysign(float("inf"), mu_re))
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


def leave_one_out_meta(effects: List[StudyEffect]) -> List[Dict[str, object]]:
    """Run leave-one-out sensitivity pooling (requires >= 3 studies)."""
    if len(effects) < 3:
        raise ValueError("leave_one_out_meta requires at least 3 studies")
    out: List[Dict[str, object]] = []
    for i, omitted in enumerate(effects):
        sub = [e for j, e in enumerate(effects) if j != i]
        res = dersimonian_laird_meta(sub)
        out.append({"omitted_study_id": omitted.study_id, **res})
    return out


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
