"""DerSimonian-Laird random-effects cross-mission meta-analysis & Benjamini-Hochberg FDR control."""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List


@dataclass(frozen=True)
class StudyEffect:
    study_id: str
    effect: float  # e.g., log2 fold change or Hedges' g
    variance: float  # sampling variance (> 0)


def _norm_two_sided_p(z: float) -> float:
    return math.erfc(abs(float(z)) / math.sqrt(2.0))


def dersimonian_laird_meta(effects: List[StudyEffect]) -> Dict[str, float]:
    """Compute random-effects pooled effect, tau^2, I^2, SE, z, and two-sided p-value."""
    if not effects:
        raise ValueError("At least one study effect is required")
    for e in effects:
        if e.variance <= 0 or not math.isfinite(e.variance) or not math.isfinite(e.effect):
            raise ValueError(f"Invalid effect/variance in study {e.study_id}")

    k = len(effects)
    w_fe = [1.0 / e.variance for e in effects]
    sum_w = sum(w_fe)
    mu_fe = sum(w * e.effect for w, e in zip(w_fe, effects)) / sum_w

    if k == 1:
        se = math.sqrt(effects[0].variance)
        z = mu_fe / se
        return {
            "k": 1.0,
            "pooled_effect": round(mu_fe, 6),
            "se": round(se, 6),
            "tau2": 0.0,
            "q_stat": 0.0,
            "i2_pct": 0.0,
            "z_score": round(z, 6),
            "p_value": _norm_two_sided_p(z),
        }

    q = sum(w * ((e.effect - mu_fe) ** 2) for w, e in zip(w_fe, effects))
    c_denom = sum_w - (sum(w * w for w in w_fe) / sum_w)
    tau2 = max(0.0, (q - (k - 1)) / c_denom) if c_denom > 0 else 0.0
    i2 = max(0.0, ((q - (k - 1)) / q) * 100.0) if q > (k - 1) and q > 0 else 0.0

    w_re = [1.0 / (e.variance + tau2) for e in effects]
    sum_w_re = sum(w_re)
    mu_re = sum(w * e.effect for w, e in zip(w_re, effects)) / sum_w_re
    se_re = math.sqrt(1.0 / sum_w_re)
    z_re = mu_re / se_re
    return {
        "k": float(k),
        "pooled_effect": round(mu_re, 6),
        "se": round(se_re, 6),
        "tau2": round(tau2, 6),
        "q_stat": round(q, 6),
        "i2_pct": round(i2, 2),
        "z_score": round(z_re, 6),
        "p_value": _norm_two_sided_p(z_re),
    }


def benjamini_hochberg_fdr(p_values: List[float]) -> List[float]:
    """Return step-up monotone Benjamini-Hochberg adjusted q-values preserving input order."""
    m = len(p_values)
    if m == 0:
        return []
    for p in p_values:
        if not (0.0 <= p <= 1.0) or not math.isfinite(p):
            raise ValueError(f"Invalid p-value: {p}")
    order = sorted(range(m), key=lambda i: p_values[i])
    q_sorted = [0.0] * m
    prev_min = 1.0
    for rev_i in range(m - 1, -1, -1):
        rank = rev_i + 1
        val = (p_values[order[rev_i]] * m) / rank
        prev_min = min(prev_min, val)
        q_sorted[rev_i] = min(1.0, prev_min)
    out = [0.0] * m
    for pos, orig_idx in enumerate(order):
        out[orig_idx] = round(q_sorted[pos], 8)
    return out
