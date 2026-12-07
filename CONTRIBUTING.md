# Contributing to `faers-dedup`

Thank you for your interest in contributing to `faers-dedup`. Contributions—including bug reports, new real-world duplicate edge-case tests, OpenFDA schema compatibility fixes, and documentation improvements—are warmly welcomed.

## Reporting Issues & Seeking Support

- **Bug Reports & Feature Requests:** Please open an issue at [github.com/jmbailey-bio/faers-dedup/issues](https://github.com/jmbailey-bio/faers-dedup/issues) with a minimal, anonymized OpenFDA JSON snippet (no protected health information) and the expected vs. observed clustering or statistical output.
- **Questions & Research Inquiries:** Open a GitHub Issue or contact Jacob M. Bailey (`jacob@northwatchbio.com`, Northwatch BioSystems).

## Development Setup & Running Tests

`faers-dedup` has **zero third-party runtime dependencies** and supports Python 3.9+.

```bash
git clone https://github.com/jmbailey-bio/faers-dedup.git
cd faers-dedup
python3 -m pip install -e .
python3 -m unittest discover -s tests -v
```

Or with `pytest`:

```bash
pytest -v
```

## Pull Request Guidelines

1. Keep the core runtime strictly **zero-dependency** (Python standard library only).
2. Any modification to deduplication heuristics in `src/faers_dedup/dedup.py` **must** preserve strict input-order invariance (`verify_order_invariance` passing across forward, reversed, and shuffled inputs).
3. Include unit tests in `tests/test_faers_dedup.py` covering every new edge case or bug fix.
4. Ensure GitHub Actions CI passes across all supported Python versions before requesting review.

## Code of Conduct

All contributors and maintainers agree to foster a respectful, constructive, and scientifically rigorous community environment.
