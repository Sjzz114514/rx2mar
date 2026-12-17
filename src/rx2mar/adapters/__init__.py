"""Database adapter namespace (legacy v1 extractors retired in v2.1.3; use `rx2mar.connect_mimic4` / `connect_nwicu`)."""
from ..engine import connect_mimic4, connect_nwicu

__all__ = ["connect_mimic4", "connect_nwicu"]
