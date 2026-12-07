"""Order-invariant pairwise Union-Find patient deduplication for OpenFDA FAERS JSON reports.

Standard report-ID deduplication misses duplicate adverse-event filings submitted by
multiple marketing authorization holders or regional regulators (e.g., EMA/AFSSAPS)
under distinct `safetyreportid` values for the same patient. This module builds an
order-invariant equivalence graph linking reports that share:
  1. The same `safetyreportid` (multi-version updates);
  2. Shared `reportduplicate.duplicatenumb` or `companynumb` identifiers;
  3. Identical demographic, drug-exposure, and reaction fingerprints within a country;
  4. Cross-country exact-start-date fingerprints sharing >= 2 MedDRA Preferred Terms.
"""

from __future__ import annotations

import itertools
import random
from collections import defaultdict
from typing import Any, Iterable


class _UnionFind:
    def __init__(self, n: int) -> None:
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if self.rank[ra] == self.rank[rb]:
            self.rank[ra] += 1


def _norm(val: Any) -> str:
    return str(val or "").strip().upper()


def _extract_duplicate_ids(report: dict[str, Any]) -> set[str]:
    ids: set[str] = set()
    cn = _norm(report.get("companynumb"))
    if len(cn) >= 5:
        ids.add(f"CN:{cn}")
    rd = report.get("reportduplicate")
    if isinstance(rd, dict):
        dn = _norm(rd.get("duplicatenumb"))
        if len(dn) >= 5:
            ids.add(f"DN:{dn}")
    elif isinstance(rd, list):
        for item in rd:
            if isinstance(item, dict):
                dn = _norm(item.get("duplicatenumb"))
                if len(dn) >= 5:
                    ids.add(f"DN:{dn}")
    return ids


def _extract_reactions(report: dict[str, Any]) -> set[str]:
    patient = report.get("patient") or {}
    out: set[str] = set()
    for rx in patient.get("reaction") or []:
        pt = _norm(rx.get("reactionmeddrapt"))
        if pt:
            out.add(pt)
    return out


def _extract_age_years(patient: dict[str, Any]) -> str:
    age_raw = patient.get("patientonsetage")
    if age_raw in (None, ""):
        return ""
    try:
        age = float(age_raw)
    except (TypeError, ValueError):
        return ""
    unit = str(patient.get("patientonsetageunit") or "801").strip()
    if unit == "800":  # Decade
        age *= 10.0
    elif unit == "802":  # Month
        age /= 12.0
    elif unit == "803":  # Week
        age /= 52.14
    elif unit == "804":  # Day
        age /= 365.25
    return str(int(round(age)))


def _extract_weight_kg(patient: dict[str, Any]) -> str:
    wt = patient.get("patientweight")
    if wt in (None, ""):
        return ""
    try:
        return str(int(round(float(wt))))
    except (TypeError, ValueError):
        return ""


def _extract_drug_startdates(report: dict[str, Any], target_drugs: set[str] | None = None) -> set[str]:
    patient = report.get("patient") or {}
    dates: set[str] = set()
    for d in patient.get("drug") or []:
        sd = _norm(d.get("drugstartdate"))
        if len(sd) < 6:
            continue
        if target_drugs:
            mp = _norm(d.get("medicinalproduct"))
            openfda = d.get("openfda") or {}
            gens = {_norm(g) for g in (openfda.get("generic_name") or [])}
            brands = {_norm(b) for b in (openfda.get("brand_name") or [])}
            blob = " ".join([mp, *gens, *brands])
            if not any(td in blob for td in target_drugs):
                continue
        dates.add(sd[:8])
    return dates


def _report_sort_key(report: dict[str, Any]) -> tuple[str, int, str]:
    srid = _norm(report.get("safetyreportid"))
    try:
        ver = int(report.get("safetyreportversion") or 0)
    except (TypeError, ValueError):
        ver = 0
    rec_dt = _norm(report.get("receiptdate"))
    return (srid, ver, rec_dt)


def deduplicate_reports(
    reports: Iterable[dict[str, Any]],
    *,
    target_drugs: Iterable[str] | None = None,
    min_shared_pts_same_country: int = 1,
    min_shared_pts_cross_country: int = 2,
) -> dict[str, Any]:
    """Collapse OpenFDA FAERS reports into order-invariant unique patient clusters.

    Returns a dictionary containing:
      - `clusters`: list of canonical cluster dicts (sorted deterministically by primary `safetyreportid`)
      - `input_reports`: total input report count
      - `unique_patients`: deduplicated patient cluster count
      - `duplicates_collapsed`: number of duplicate reports merged
      - `link_reasons`: counts of links formed by each heuristic tier
    """
    ordered = sorted(list(reports), key=_report_sort_key)
    n = len(ordered)
    if n == 0:
        return {
            "input_reports": 0,
            "unique_patients": 0,
            "duplicates_collapsed": 0,
            "link_reasons": {},
            "clusters": [],
        }

    td_set = {_norm(t) for t in (target_drugs or []) if _norm(t)} or None
    uf = _UnionFind(n)
    reasons: dict[str, int] = defaultdict(int)

    by_srid: dict[str, list[int]] = defaultdict(list)
    by_dupid: dict[str, list[int]] = defaultdict(list)
    by_same_country_fp: dict[tuple[str, str, str, str, str], list[int]] = defaultdict(list)
    by_cross_country_fp: dict[tuple[str, str, str, str], list[int]] = defaultdict(list)
    reactions_by_idx: list[set[str]] = []

    for idx, rep in enumerate(ordered):
        srid = _norm(rep.get("safetyreportid"))
        if srid:
            by_srid[srid].append(idx)
        for did in _extract_duplicate_ids(rep):
            by_dupid[did].append(idx)

        patient = rep.get("patient") or {}
        country = _norm(rep.get("occurcountry") or rep.get("primarysourcecountry"))
        sex = _norm(patient.get("patientsex"))
        age = _extract_age_years(patient)
        wt = _extract_weight_kg(patient)
        rx = _extract_reactions(rep)
        reactions_by_idx.append(rx)

        starts = _extract_drug_startdates(rep, td_set)
        if sex and (age or wt):
            for sd in starts:
                if country:
                    by_same_country_fp[(country, sex, age, wt, sd)].append(idx)
                if age and wt and len(sd) == 8:
                    by_cross_country_fp[(sex, age, wt, sd)].append(idx)

    # 1. Same safetyreportid (version updates)
    for idxs in by_srid.values():
        if len(idxs) > 1:
            for a, b in itertools.combinations(idxs, 2):
                if uf.find(a) != uf.find(b):
                    uf.union(a, b)
                    reasons["safetyreportid_version"] += 1

    # 2. Shared reportduplicate.duplicatenumb / companynumb
    for idxs in by_dupid.values():
        if len(idxs) > 1:
            for a, b in itertools.combinations(idxs, 2):
                if uf.find(a) != uf.find(b):
                    uf.union(a, b)
                    reasons["duplicate_or_company_number"] += 1

    # 3. Same-country demographic + startdate + shared PT(s)
    for idxs in by_same_country_fp.values():
        if len(idxs) > 1:
            for a, b in itertools.combinations(idxs, 2):
                if len(reactions_by_idx[a] & reactions_by_idx[b]) >= min_shared_pts_same_country:
                    if uf.find(a) != uf.find(b):
                        uf.union(a, b)
                        reasons["same_country_fingerprint"] += 1

    # 4. Cross-country exact startdate + age/weight/sex + >=2 shared PTs
    for idxs in by_cross_country_fp.values():
        if len(idxs) > 1:
            for a, b in itertools.combinations(idxs, 2):
                if len(reactions_by_idx[a] & reactions_by_idx[b]) >= min_shared_pts_cross_country:
                    if uf.find(a) != uf.find(b):
                        uf.union(a, b)
                        reasons["cross_country_exact_fingerprint"] += 1

    grouped: dict[int, list[int]] = defaultdict(list)
    for idx in range(n):
        grouped[uf.find(idx)].append(idx)

    clusters = []
    for member_idxs in grouped.values():
        members = [ordered[i] for i in member_idxs]
        # Representative is the highest version / latest receiptdate report in the cluster
        rep = max(members, key=_report_sort_key)
        all_srids = sorted({_norm(m.get("safetyreportid")) for m in members if _norm(m.get("safetyreportid"))})
        merged_pts = sorted(set().union(*(reactions_by_idx[i] for i in member_idxs)))
        clusters.append(
            {
                "cluster_id": all_srids[0] if all_srids else f"CLUSTER_{member_idxs[0]}",
                "member_count": len(members),
                "safetyreportids": all_srids,
                "reactions": merged_pts,
                "representative": rep,
                "members": members,
            }
        )

    clusters.sort(key=lambda c: c["cluster_id"])
    return {
        "input_reports": n,
        "unique_patients": len(clusters),
        "duplicates_collapsed": n - len(clusters),
        "link_reasons": dict(reasons),
        "clusters": clusters,
    }


def verify_order_invariance(
    reports: list[dict[str, Any]],
    *,
    target_drugs: Iterable[str] | None = None,
    seed: int = 42,
) -> bool:
    """Assert identical cluster partitions under forward, reversed, and shuffled input orderings."""
    base = deduplicate_reports(reports, target_drugs=target_drugs)
    base_sig = [tuple(c["safetyreportids"]) for c in base["clusters"]]

    rev = deduplicate_reports(list(reversed(reports)), target_drugs=target_drugs)
    rev_sig = [tuple(c["safetyreportids"]) for c in rev["clusters"]]
    if base_sig != rev_sig:
        return False

    rng = random.Random(seed)
    shuf = list(reports)
    rng.shuffle(shuf)
    shuf_res = deduplicate_reports(shuf, target_drugs=target_drugs)
    shuf_sig = [tuple(c["safetyreportids"]) for c in shuf_res["clusters"]]
    return base_sig == shuf_sig
