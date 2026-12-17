"""Deprecated v1 NWICU adapter stub (retired in rx2mar v2.1.3).

The legacy v1 adapter targeted obsolete `DrugOntology` v1 APIs. Use
`rx2mar.connect_nwicu()` / `rx2mar.Rx2MarEngine` for all NWICU CSV/gz
extraction, or `scripts/v2_10b_build_nwicu.py` to inspect the frozen
analytical warehouse builder.
"""
from __future__ import annotations

import warnings
from ..engine import connect_nwicu

__all__ = ["NwicuExtractor", "connect_nwicu"]


class NwicuExtractor:
    """Retired v1 extractor; raises RuntimeError directing callers to `rx2mar.connect_nwicu()`."""

    def __init__(self, *args, **kwargs) -> None:
        warnings.warn(
            "rx2mar.adapters.nwicu.NwicuExtractor was retired in v2.1.3; "
            "use rx2mar.connect_nwicu() / Rx2MarEngine instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        raise RuntimeError(
            "Legacy v1 NwicuExtractor has been retired. "
            "Use `db = rx2mar.connect_nwicu(data_dir)` and `db.extract_events(...)` instead."
        )
