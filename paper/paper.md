---
title: 'faers-dedup: Order-invariant cross-manufacturer patient deduplication and entry-level suspect auditing for FDA FAERS'
tags:
  - Python
  - pharmacovigilance
  - FAERS
  - OpenFDA
  - drug safety
  - disproportionality analysis
authors:
  - name: Jacob M. Bailey
    orcid: 0009-0000-6433-5772
    affiliation: 1
affiliations:
  - name: Northwatch BioSystems, Maine, United States
    index: 1
date: 07 December 2026
bibliography: paper.bib
---

# Summary

The U.S. Food and Drug Administration Adverse Event Reporting System (FAERS), accessed programmatically through OpenFDA [@kasshout2016openfda], is a primary public resource for post-marketing pharmacovigilance and drug–drug interaction (DDI) signal detection. However, reproducible pharmacovigilance analysis is frequently undermined by two structural artifacts: duplicate reports filed for the same patient by multiple manufacturers or national regulators under distinct report identifiers, and flattened search arrays that conflate concomitant exposures with primary suspect drugs.

`faers-dedup` is a lightweight, zero-dependency Python package that provides order-invariant pairwise Union-Find patient deduplication, strict entry-level suspect and indication binding, disjoint 2×2 disproportionality testing with exact two-sided Fisher *p*-values, and a fail-fast OpenFDA API client.

# Statement of Need

Spontaneous pharmacovigilance databases routinely accumulate multiple filings for a single clinical event—for example, when both a national authority (such as EMA or AFSSAPS) and multiple marketing authorization holders report the same patient under separate `safetyreportid` values [@poluzzi2012data; @tregunno2014deduplication]. Deduplicating solely on report identifier or greedy sequential matching leaves cross-manufacturer clusters intact or produces order-dependent partitions that shift when input JSON files are reordered.

In oncology pharmacovigilance, even a single uncollapsed cluster can invert clinical conclusions. In a recent audit of 4,586 OpenFDA reports for the KRAS G12C inhibitors sotorasib and adagrasib [@bailey2026kras], naive report-level counts produced an apparent pulmonary toxicity interaction for adagrasib plus immune checkpoint inhibitors (*p* = 3.4 × 10⁻⁷) and an apparent QTc interaction (*p* = 0.027). Case-level deduplication revealed that 8 of 10 pneumonitis reports belonged to one European patient and all 3 QTc reports belonged to one French patient; collapsing cross-manufacturer duplicates rendered both signals non-significant (*p* = 0.095 and *p* = 0.426) while preserving a genuine sotorasib-plus-immunotherapy hepatotoxicity signal (*p* = 8.8 × 10⁻⁶).

Similarly, OpenFDA's Elasticsearch index flattens `patient.drug[]` arrays, meaning that API-level queries combining a drug name with `drugcharacterization:1` match any report where the target drug was merely concomitant whenever another drug on the report was listed as primary suspect. `faers-dedup` eliminates both failure modes in a transparent, testable Python library usable directly in academic, clinical, and regulatory pipelines.

# State of the Field

Existing open-source and regulatory pharmacovigilance ecosystems address complementary layers of FAERS analysis. Web-based platforms such as OpenVigil FDA [@bohm2016openvigil] provide cleaned quarterly FAERS snapshots and interactive disproportionality queries but do not expose a programmable, order-invariant cross-manufacturer Union-Find deduplication engine for raw OpenFDA JSON streams. Probabilistic record-linkage algorithms such as VigiMatch [@tregunno2014deduplication] achieve strong duplicate detection in centralized regulatory warehouses (e.g., VigiBase) but are proprietary or tightly coupled to internal database schemas. In R, the DiAna ecosystem [@giunchi2023challenges; @fusaroli2024diana] offers comprehensive quarterly FAERS cleaning and open drug-name standardization dictionaries. `faers-dedup` fills an orthogonal gap for Python-based computational pharmacology workflows operating directly on live OpenFDA JSON responses: it requires zero third-party dependencies, guarantees permutation-invariant patient clustering via deterministic Union-Find, enforces entry-level suspect binding to prevent Elasticsearch array leakage, and enforces strictly disjoint 2×2 Fisher testing.

# Key Features

1. **Order-Invariant Union-Find Patient Deduplication (`deduplicate_reports`):** Deterministically sorts incoming OpenFDA JSON records and constructs a transitive equivalence graph across four tiers: (a) identical `safetyreportid` version updates; (b) shared `reportduplicate.duplicatenumb` (handling both dictionary and list encodings) or `companynumb` identifiers; (c) same-country demographic, drug start-date, and shared MedDRA Preferred Term fingerprints; and (d) cross-country exact-start-date fingerprints sharing at least two MedDRA reactions. A built-in `verify_order_invariance` helper confirms identical partitions across forward, reversed, and shuffled permutations.
2. **Entry-Level Suspect & Indication Binding (`bind_entry_suspect`):** Evaluates drug names, suspect roles (`drugcharacterization`), and `drugindication` strings strictly within each individual `patient.drug[]` object, eliminating flattened-array role leakage.
3. **Disjoint 2×2 Disproportionality Statistics (`disjoint_2x2_stats`):** Enforces strictly disjoint comparator arms (raising an error if dual-exposed patients remain), computes exact two-sided Fisher *p*-values via integer combinatorics without external scientific dependencies, and reports both uncorrected and Haldane–Anscombe 0.5 continuity-corrected odds ratios with Woolf/Wald 95% confidence intervals.
4. **Fail-Fast OpenFDA Client (`OpenFDAClient`):** Supports authenticated `OPENFDA_API_KEY` requests (up to 120,000 requests/day), polite rate spacing, exponential backoff on transient HTTP 429/5xx faults, and strict error semantics distinguishing genuine empty queries (`NOT_FOUND`) from malformed endpoints or API failures.

# Research Impact and Availability

`faers-dedup` is released under the MIT License with automated multi-version Python CI testing (Python 3.11–3.13), zero third-party runtime dependencies, and a client-side interactive browser playground at [https://northwatchbio.com/faers-dedup.html](https://northwatchbio.com/faers-dedup.html), enabling drop-in adoption across reproducible pharmacovigilance manuscripts, real-world evidence pipelines, and regulatory safety audits.

# References
