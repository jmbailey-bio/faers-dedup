"""faers-dedup: Order-invariant cross-manufacturer FAERS patient deduplication & disproportionality."""

from .dedup import deduplicate_reports, verify_order_invariance
from .disproportionality import bind_entry_suspect, disjoint_2x2_stats, fisher_exact_two_sided
from .openfda_client import OpenFDAClient

__version__ = "0.1.0"
__all__ = [
    "deduplicate_reports",
    "verify_order_invariance",
    "bind_entry_suspect",
    "disjoint_2x2_stats",
    "fisher_exact_two_sided",
    "OpenFDAClient",
]
