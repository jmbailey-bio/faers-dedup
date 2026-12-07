"""Entry-level suspect drug binding and strictly disjoint 2x2 disproportionality tests."""

from __future__ import annotations

import math
from typing import Any, Iterable


def _norm(val: Any) -> str:
    return str(val or "").strip().upper()


def bind_entry_suspect(
    report: dict[str, Any],
    drug_terms: Iterable[str],
    *,
    indication_terms: Iterable[str] | None = None,
    allowed_roles: set[str] | None = None,
) -> bool:
    """Return True iff an individual `patient.drug[]` object matches drug, suspect role, and indication.

    Prevents OpenFDA's flattened-array leakage where `drugcharacterization:1` on an unrelated
    co-reported drug falsely qualifies a concomitant (`2`) or interacting (`3`) target drug.
    """
    roles = allowed_roles if allowed_roles is not None else {"1"}
    d_terms = [_norm(t) for t in drug_terms if _norm(t)]
    i_terms = [_norm(t) for t in (indication_terms or []) if _norm(t)]
    patient = report.get("patient") or {}

    for drug in patient.get("drug") or []:
        role = str(drug.get("drugcharacterization") or "").strip()
        if roles and role not in roles:
            continue
        openfda = drug.get("openfda") or {}
        drug_blob = " ".join(
            [
                _norm(drug.get("medicinalproduct")),
                *(_norm(x) for x in (openfda.get("generic_name") or [])),
                *(_norm(x) for x in (openfda.get("brand_name") or [])),
                *(_norm(x) for x in (openfda.get("substance_name") or [])),
            ]
        )
        if not any(dt in drug_blob for dt in d_terms):
            continue
        if i_terms:
            ind = _norm(drug.get("drugindication"))
            if not any(it in ind for it in i_terms):
                continue
        return True
    return False


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Exact two-sided Fisher's test p-value using pure-Python integer combinatorics (zero SciPy dependency)."""
    if min(a, b, c, d) < 0:
        raise ValueError("Contingency table cells must be non-negative integers")
    row1 = a + b
    row2 = c + d
    col1 = a + c
    total = row1 + row2
    if total == 0:
        return 1.0

    denom = math.comb(total, col1)

    def prob(x: int) -> float:
        return (math.comb(row1, x) * math.comb(row2, col1 - x)) / denom

    p_obs = prob(a)
    lo = max(0, col1 - row2)
    hi = min(row1, col1)
    p_sum = 0.0
    tol = 1e-12
    for x in range(lo, hi + 1):
        px = prob(x)
        if px <= p_obs + tol:
            p_sum += px
    return min(1.0, p_sum)


def disjoint_2x2_stats(
    arm1_patient_ids: set[str],
    arm1_event_ids: set[str],
    arm2_patient_ids: set[str],
    arm2_event_ids: set[str],
) -> dict[str, Any]:
    """Compute strictly disjoint 2x2 odds ratio, 95% Wald/Woolf CI, and exact two-sided Fisher p-value."""
    overlap = arm1_patient_ids & arm2_patient_ids
    if overlap:
        raise ValueError(f"Exposed arms are not disjoint: {len(overlap)} overlapping patient(s) must be excluded first.")
    if not arm1_event_ids.issubset(arm1_patient_ids) or not arm2_event_ids.issubset(arm2_patient_ids):
        raise ValueError("Event patient IDs must be subsets of their respective arm denominators.")

    a = len(arm1_event_ids)
    b = len(arm1_patient_ids) - a
    c = len(arm2_event_ids)
    d = len(arm2_patient_ids) - c

    p_val = fisher_exact_two_sided(a, b, c, d)

    # Exact uncorrected sample OR
    if b == 0 or c == 0:
        or_uncorrected: float | None = float("inf") if (a > 0 and d > 0) else (0.0 if a == 0 else None)
    else:
        or_uncorrected = (a * d) / (b * c)

    # Haldane-Anscombe 0.5 continuity correction when any cell is zero
    zero_cell = min(a, b, c, d) == 0
    aa, bb, cc, dd = (a + 0.5, b + 0.5, c + 0.5, d + 0.5) if zero_cell else (float(a), float(b), float(c), float(d))
    or_est = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(or_est) - 1.959963984540054 * se)
    ci_hi = math.exp(math.log(or_est) + 1.959963984540054 * se)

    return {
        "a": a,
        "b": b,
        "c": c,
        "d": d,
        "arm1_rate_pct": round(100.0 * a / max(1, a + b), 2),
        "arm2_rate_pct": round(100.0 * c / max(1, c + d), 2),
        "or_uncorrected": None if or_uncorrected is None else (float("inf") if math.isinf(or_uncorrected) else round(or_uncorrected, 4)),
        "or_reported": round(or_est, 4),
        "continuity_corrected": zero_cell,
        "ci95_low": round(ci_lo, 4),
        "ci95_high": round(ci_hi, 4),
        "fisher_p": p_val,
    }
