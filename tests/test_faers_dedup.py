"""Comprehensive unit tests for faers-dedup."""

from __future__ import annotations

import math
import unittest

from faers_dedup import (
    bind_entry_suspect,
    deduplicate_reports,
    disjoint_2x2_stats,
    fisher_exact_two_sided,
    verify_order_invariance,
)


def _mk_report(
    srid: str,
    *,
    version: str = "1",
    country: str = "FR",
    sex: str = "2",
    age: str = "61",
    weight: str = "86",
    dupid: str = "",
    company: str = "",
    drugs: list[dict] | None = None,
    reactions: list[str] | None = None,
) -> dict:
    rep: dict = {
        "safetyreportid": srid,
        "safetyreportversion": version,
        "occurcountry": country,
        "patient": {
            "patientsex": sex,
            "patientonsetage": age,
            "patientonsetageunit": "801",
            "patientweight": weight,
            "drug": drugs or [
                {
                    "medicinalproduct": "ADAGRASIB",
                    "drugcharacterization": "1",
                    "drugindication": "NON-SMALL CELL LUNG CANCER",
                    "drugstartdate": "20250601",
                }
            ],
            "reaction": [{"reactionmeddrapt": r} for r in (reactions or ["PNEUMONITIS"])],
        },
    }
    if dupid:
        rep["reportduplicate"] = {"duplicatenumb": dupid}
    if company:
        rep["companynumb"] = company
    return rep


class TestFaersDedup(unittest.TestCase):
    def test_eight_copy_eu_cluster_collapses_to_single_patient(self) -> None:
        reports = [
            _mk_report(str(26471083 + i), dupid="EU-AFSSAPS-PP2026000230", reactions=["PNEUMONITIS"])
            for i in range(8)
        ]
        # Plus one distinct patient
        reports.append(_mk_report("90000001", country="US", sex="1", age="70", weight="78", reactions=["PNEUMONITIS"]))
        res = deduplicate_reports(reports, target_drugs=["ADAGRASIB"])
        self.assertEqual(res["input_reports"], 9)
        self.assertEqual(res["unique_patients"], 2)
        self.assertEqual(res["duplicates_collapsed"], 7)
        self.assertTrue(verify_order_invariance(reports, target_drugs=["ADAGRASIB"]))

    def test_list_valued_reportduplicate_and_cross_country_fingerprint(self) -> None:
        r1 = _mk_report("1001", country="BE", sex="2", age="64", weight="86", reactions=["PNEUMONITIS", "DYSPNOEA"])
        r1["reportduplicate"] = [{"duplicatenumb": "BE-MIRATI-2025-001"}]
        r2 = _mk_report("1002", country="US", sex="2", age="64", weight="86", reactions=["PNEUMONITIS", "DYSPNOEA"])
        res = deduplicate_reports([r1, r2], target_drugs=["ADAGRASIB"])
        self.assertEqual(res["unique_patients"], 1)
        self.assertTrue(verify_order_invariance([r1, r2], target_drugs=["ADAGRASIB"]))

    def test_order_invariance_under_chain_merges(self) -> None:
        r1 = _mk_report("1", dupid="DUP-CHAIN-01", company="COMP-A", reactions=["HEPATITIS"])
        r2 = _mk_report("2", dupid="DUP-CHAIN-01", company="COMP-B", reactions=["HEPATITIS"])
        r3 = _mk_report("3", dupid="", company="COMP-B", reactions=["HEPATITIS"])
        r4 = _mk_report("4", country="DE", sex="1", age="55", weight="72", reactions=["RASH"])
        reports = [r1, r2, r3, r4]
        res = deduplicate_reports(reports)
        self.assertEqual(res["unique_patients"], 2)
        self.assertTrue(verify_order_invariance(reports))

    def test_bind_entry_suspect_blocks_flattened_array_leakage(self) -> None:
        # Adagrasib is concomitant (char=2), while pembrolizumab is suspect (char=1)
        rep = _mk_report(
            "5001",
            drugs=[
                {"medicinalproduct": "PEMBROLIZUMAB", "drugcharacterization": "1", "drugindication": "NON-SMALL CELL LUNG CANCER"},
                {"medicinalproduct": "ADAGRASIB", "drugcharacterization": "2", "drugindication": "NON-SMALL CELL LUNG CANCER"},
            ],
        )
        self.assertFalse(bind_entry_suspect(rep, ["ADAGRASIB"], indication_terms=["NON-SMALL CELL LUNG"]))
        self.assertTrue(bind_entry_suspect(rep, ["PEMBROLIZUMAB"], indication_terms=["NON-SMALL CELL LUNG"]))
        self.assertTrue(bind_entry_suspect(rep, ["ADAGRASIB"], allowed_roles={"1", "2"}))

    def test_disjoint_2x2_and_exact_fisher(self) -> None:
        # Classic Sotorasib + IO DILI vs Sotorasib (no IO): 10/84 vs 31/1739
        a1 = {f"p1_{i}" for i in range(84)}
        e1 = {f"p1_{i}" for i in range(10)}
        a2 = {f"p2_{i}" for i in range(1739)}
        e2 = {f"p2_{i}" for i in range(31)}
        stats = disjoint_2x2_stats(a1, e1, a2, e2)
        self.assertAlmostEqual(stats["or_reported"], 7.4455, places=3)
        self.assertLess(stats["fisher_p"], 1e-5)

        # Overlapping arms must raise ValueError
        with self.assertRaises(ValueError):
            disjoint_2x2_stats({"p1", "shared"}, {"p1"}, {"p2", "shared"}, set())

    def test_zero_cell_continuity_correction_and_uncorrected_inf(self) -> None:
        a1 = {f"s_{i}" for i in range(81)}
        e1 = {f"s_{i}" for i in range(10)}
        a2 = {f"a_{i}" for i in range(31)}
        stats = disjoint_2x2_stats(a1, e1, a2, set())
        self.assertTrue(stats["continuity_corrected"])
        self.assertTrue(math.isinf(stats["or_uncorrected"]))
        self.assertAlmostEqual(stats["or_reported"], 9.2483, places=2)
        self.assertAlmostEqual(stats["fisher_p"], 0.0593, places=3)

    def test_fisher_exact_known_reference(self) -> None:
        # Exact reference: 2x2 [[1, 9], [11, 3]] -> two-sided Fisher p = 0.002759456
        p = fisher_exact_two_sided(1, 9, 11, 3)
        self.assertAlmostEqual(p, 0.002759456, places=6)


if __name__ == "__main__":
    unittest.main()
