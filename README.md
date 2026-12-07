# faers-dedup

[![CI](https://github.com/jmbailey-bio/faers-dedup/actions/workflows/ci.yml/badge.svg)](https://github.com/jmbailey-bio/faers-dedup/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/jmbailey-bio/faers-dedup)](https://github.com/jmbailey-bio/faers-dedup/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Live Playground](https://img.shields.io/badge/Live%20Demo-northwatchbio.com%2Ffaers--dedup-0ea5e9)](https://northwatchbio.com/faers-dedup.html)

**Order-invariant cross-manufacturer patient deduplication and entry-level suspect disproportionality auditing for FDA FAERS (OpenFDA).**

Zero external runtime dependencies (pure Python 3.9+ standard library) · **[Try the Live Interactive Browser Playground →](https://northwatchbio.com/faers-dedup.html)**

## Why `faers-dedup`?

Two well-known artifacts routinely corrupt naive OpenFDA FAERS pharmacovigilance analyses:

1. **Cross-manufacturer duplicate clusters:** When regional authorities (such as EMA or AFSSAPS) and multiple marketing authorization holders file distinct `safetyreportid` entries for the *same patient*, simple report-ID deduplication fails. In real oncology datasets, a single 8-copy European duplicate cluster can manufacture a spurious *p* < 10⁻⁶ drug–drug interaction that vanishes completely once collapsed to unique patients.
2. **Flattened drug-array suspect leakage:** OpenFDA indexes `patient.drug[]` fields flatly, so querying a drug together with `drugcharacterization:1` matches reports where the target drug was merely concomitant (`2`) as long as *any other* co-reported drug was primary suspect (`1`).

`faers-dedup` resolves both issues deterministically:
- **Order-invariant pairwise Union-Find deduplication** across `safetyreportid` versions, `reportduplicate.duplicatenumb` (dict or array), `companynumb`, and same-country / cross-country demographic + exposure + MedDRA reaction fingerprints.
- **Built-in permutation verification (`verify_order_invariance`)** guaranteeing identical patient clusters regardless of JSON ingestion order.
- **Entry-level suspect & indication binding (`bind_entry_suspect`)** tied strictly to the target `patient.drug[]` object.
- **Strictly disjoint 2×2 statistics (`disjoint_2x2_stats`)** enforcing non-overlapping arms, exact two-sided Fisher *p*-values, uncorrected + Haldane–Anscombe 0.5-corrected odds ratios, and Woolf/Wald 95% confidence intervals.
- **Fail-fast `OpenFDAClient`** supporting `OPENFDA_API_KEY` and distinguishing explicit `NOT_FOUND` (0) from transient/endpoint errors.

## Installation

```bash
pip install git+https://github.com/jmbailey-bio/faers-dedup.git@v0.1.0
```

## Quickstart

```python
from faers_dedup import (
    deduplicate_reports,
    verify_order_invariance,
    bind_entry_suspect,
    disjoint_2x2_stats,
)

# 1. Collapse raw OpenFDA JSON reports into order-invariant unique patient clusters
result = deduplicate_reports(raw_reports, target_drugs=["ADAGRASIB", "SOTORASIB"])
assert verify_order_invariance(raw_reports, target_drugs=["ADAGRASIB", "SOTORASIB"])
print(f"Collapsed {result['duplicates_collapsed']} duplicates -> {result['unique_patients']} patients")

# 2. Bind suspect role & indication directly on each cluster's representative drug object
nsclc_suspect_ids = {
    c["cluster_id"]
    for c in result["clusters"]
    if bind_entry_suspect(c["representative"], ["ADAGRASIB"], indication_terms=["NON-SMALL CELL LUNG"])
}
```

## Running Tests & Contributing

```bash
python3 -m unittest discover -s tests -v
```

See [CONTRIBUTING.md](CONTRIBUTING.md) for issue reporting, contribution guidelines, and support.

## Citation

If you use `faers-dedup` in published pharmacovigilance or drug-safety research, please cite [CITATION.cff](CITATION.cff) and the *Journal of Open Source Software* manuscript in [`paper/paper.md`](paper/paper.md).

**Author:** Jacob M. Bailey · Northwatch BioSystems (Maine) · ORCID [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772) · `jacob@northwatchbio.com`
