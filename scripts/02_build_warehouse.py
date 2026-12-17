"""
Milestone 2 Script: Build the full harmonized Parquet warehouse for MIMIC-IV v3.1
(all adult admissions LOS >= 24h across 2008-2022) and NWICU v0.1.0 (all adult
admissions LOS >= 24h across 2020-2022).

Usage:
  python scripts/02_build_warehouse.py --limit 5000   # fast smoke test
  python scripts/02_build_warehouse.py                # full production warehouse
"""
import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rx2mar.ontology import DrugOntology
from rx2mar.adapters.mimic4 import Mimic4Extractor
from rx2mar.adapters.nwicu import NwicuExtractor


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=None, help="Optional admission limit for smoke testing")
    parser.add_argument("--skip-mimic", action="store_true")
    parser.add_argument("--skip-nwicu", action="store_true")
    args = parser.parse_args()

    t0 = time.time()
    with open(ROOT / "configs" / "databases.json", "r", encoding="utf-8") as f:
        db_cfg = json.load(f)
    ont = DrugOntology.from_file(ROOT / "configs" / "drug_ontology.json")

    out_dir = Path(db_cfg["warehouse_dir"])
    if args.limit:
        out_dir = out_dir / f"smoke_{args.limit}"

    if not args.skip_mimic:
        m_ext = Mimic4Extractor(db_cfg["mimic4"], ont)
        m_paths = m_ext.extract_warehouse(out_dir, limit_hadms=args.limit)
        print("[OK] MIMIC-IV outputs:", {k: str(v) for k, v in m_paths.items()}, flush=True)

    if not args.skip_nwicu:
        n_ext = NwicuExtractor(db_cfg["nwicu"], ont)
        n_paths = n_ext.extract_warehouse(out_dir, limit_hadms=args.limit)
        print("[OK] NWICU outputs:", {k: str(v) for k, v in n_paths.items()}, flush=True)

    print(f"\nALL WAREHOUSE BUILDS COMPLETE in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
