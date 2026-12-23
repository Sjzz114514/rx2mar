"""
rx2mar Command-Line Interface (v2.1.4 — Audit-Hardened).

Examples:
  # 1. Offline pre-study formulary discordance lookup across 708 MIMIC-IV tokens (340 NWICU-matched):
  python -m rx2mar screen --drugs heparin,methylprednisolone,clopidogrel,haloperidol,fentanyl
  python -m rx2mar screen --dual-hospital-same-dir --top 15

  # 2. Extract events, reconcile cohort, and run automated ascertainment QC (safe negative window args!):
  python -m rx2mar reconcile --db mimic4 --dsn "host=localhost dbname=mimiciv user=postgres" \\
      --cohort my_cohort.csv --drugs heparin,methylprednisolone --window-start -6 --window-end 24 --out ./rx2mar_out
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from .engine import audit_exposure, connect_mimic4, connect_nwicu, reconcile_cohort, screen_drug_risk

_VALID_CLI_ROUTES = frozenset({
    "iv", "sc", "enteral", "im", "topical_other",
    "parenteral_unspecified", "unresolved_ambiguous", "unresolved_orphan",
})


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="rx2mar",
        description="rx2mar: Inpatient EHR medication exposure reconciliation and ascertainment auditing CLI.",
    )
    sub = parser.add_subparsers(dest="cmd", required=True)

    # Subcommand 1: screen (offline formulary atlas)
    p_scr = sub.add_parser("screen", help="Offline descriptive formulary discordance lookup (708 MIMIC-IV tokens).")
    p_scr.add_argument("--drugs", type=str, default=None, help="Comma-separated drug names or canonical tokens.")
    p_scr.add_argument("--triage-band", type=str, default=None, choices=["High", "Moderate", "Low", "VeryLow", "Sparse"], help="Filter by MIMIC-IV operational triage heuristic.")
    p_scr.add_argument("--dual-hospital-same-dir", action="store_true", help="Show drugs flagged with >=20% discordance in the SAME direction in both MIMIC-IV and NWICU (requires atlas denominator support; 62 flagged entries).")
    p_scr.add_argument("--dual-hospital-any-dir", action="store_true", help="Show drugs with >=20% discordance in ANY direction in both MIMIC-IV and NWICU.")
    p_scr.add_argument("--domain", type=str, default=None, help="Filter formulary domain (e.g., Systemic_Therapeutic).")
    p_scr.add_argument("--include-sparse-aliases", action="store_true", help="Include sparse/alias token variants.")
    p_scr.add_argument("--top", type=int, default=20, help="Maximum rows to display (positive integer, default: 20).")
    p_scr.add_argument("--out", type=str, default=None, help="Optional CSV path to save screening table.")

    # Subcommand 2: reconcile (safe numeric --window-start / --window-end fixing P1-11!)
    p_rec = sub.add_parser("reconcile", help="Run 3-step reconciliation (events + cohort + QC card) on MIMIC-IV or NWICU.")
    p_rec.add_argument("--db", required=True, choices=["mimic4", "nwicu"], help="Target EHR database backend.")
    p_rec.add_argument("--dsn", type=str, default="host=localhost port=5432 dbname=mimiciv user=postgres", help="PostgreSQL DSN for mimic4.")
    p_rec.add_argument("--data-dir", type=str, default=None, help="Local NWICU data directory (required for --db nwicu).")
    p_rec.add_argument("--cohort", required=True, type=str, help="Input cohort CSV containing id-col, hadm-col, and index-col.")
    p_rec.add_argument("--drugs", required=True, type=str, help="Comma-separated drugs to reconcile.")
    p_rec.add_argument("--window-start", type=float, default=-6.0, help="Window start hours relative to index-col (default: -6.0).")
    p_rec.add_argument("--window-end", type=float, default=24.0, help="Window end hours relative to index-col (default: 24.0).")
    p_rec.add_argument("--full-admission", action="store_true", help="Extract entire admission without a relative hour window.")
    p_rec.add_argument("--id-col", type=str, default="hadm_id", help="Unique cohort row/stay ID column (default: hadm_id).")
    p_rec.add_argument("--hadm-col", type=str, default="hadm_id", help="Hospital admission ID linkage column (default: hadm_id).")
    p_rec.add_argument("--index-col", type=str, default="admittime", help="Anchor timestamp column (default: admittime).")
    p_rec.add_argument("--exit-col", type=str, default=None, help="Optional cohort exit timestamp column for strict <= exit censoring.")
    p_rec.add_argument("--route", type=str, default=None, help="Optional route filter (e.g. 'iv' or 'iv,sc').")
    p_rec.add_argument("--route-track", type=str, default="track2a", choices=["track1", "track2a"], help="Route track used when --route is set.")
    p_rec.add_argument("--apply-clinical-priors", action="store_true", help="Enable opt-in Track 2B priors for generic Injection routes.")
    p_rec.add_argument("--no-icu-pump", action="store_true", help="Exclude MIMIC-IV icu.inputevents.")
    p_rec.add_argument("--no-ed-pyxis", action="store_true", help="Exclude MIMIC-IV ed.pyxis provenance.")
    p_rec.add_argument("--include-nwicu-confirmed", action="store_true", help="Include NWICU Confirmed slots (sensitivity only).")
    p_rec.add_argument("--detailed", action="store_true", help="Include 5-state provenance and per-channel flags.")
    p_rec.add_argument("--outcome", type=str, default=None, help="Optional strict binary {0,1} outcome column.")
    p_rec.add_argument("--covariates", type=str, default=None, help="Optional comma-separated covariate columns.")
    p_rec.add_argument("--subject-id-col", type=str, default=None, help="Optional patient ID column for clustered residual diagnostics.")
    p_rec.add_argument("--in-high-emar-era-col", type=str, default=None, help="Optional precomputed 0/1 high-eMAR era column.")
    p_rec.add_argument("--anchor-year-group-col", type=str, default=None, help="Optional native MIMIC-IV anchor_year_group column.")
    p_rec.add_argument("--anchor-year-col", type=str, default=None, help="Optional native MIMIC-IV anchor_year column (paired with anchor_year_group).")
    p_rec.add_argument("--admittime-col", type=str, default="admittime", help="Calendar admission timestamp column for era derivation (distinct from --index-col).")
    p_rec.add_argument("--out", required=True, type=str, help="Output directory for events.csv, cohort_exposure.csv, qc_card.csv.")

    args = parser.parse_args(argv)

    if args.cmd == "screen":
        if args.top is not None and int(args.top) <= 0:
            parser.error(f"--top must be a positive integer, got {args.top}")
        res_full = screen_drug_risk(
            drugs=args.drugs,
            triage_band=args.triage_band,
            dual_hospital_same_dir_only=args.dual_hospital_same_dir,
            dual_hospital_any_dir_only=args.dual_hospital_any_dir,
            domain=args.domain,
            include_sparse_aliases=args.include_sparse_aliases,
            top_n=None,
        )
        if args.out:
            Path(args.out).parent.mkdir(parents=True, exist_ok=True)
            res_full.to_csv(args.out, index=False)
            print(f"Saved full screening table ({len(res_full)} rows) -> {args.out}")
        res_show = res_full.head(int(args.top)) if args.top is not None else res_full
        show_cols = [c for c in ["clean_tok", "match_type", "m4_p_pos", "m4_r1_pct", "m4_r2_pct", "nw_p_pos", "nw_r1_pct", "nw_r2_pct", "dual_hosp_same_dir_ge20", "observed_workflow_features"] if c in res_show.columns]
        print(res_show[show_cols].to_string(index=False))
        if res_full.attrs.get("unmatched_queries"):
            print(f"Unmatched queries: {res_full.attrs['unmatched_queries']}")
        return 0

    if args.cmd == "reconcile":
        try:
            coh = pd.read_csv(args.cohort)
        except (FileNotFoundError, pd.errors.EmptyDataError, OSError) as exc:
            parser.error(f"Could not load --cohort '{args.cohort}': {exc}")
        if coh.empty:
            parser.error("Input cohort CSV is empty (0 rows).")
        for req_c in [args.id_col, args.hadm_col, args.index_col]:
            if req_c not in coh.columns:
                parser.error(f"Input cohort CSV is missing required column '{req_c}'.")
        route_arg = [x.strip().lower() for x in args.route.split(",") if x.strip()] if args.route else None
        if route_arg is not None:
            bad_rts = [r for r in route_arg if r not in _VALID_CLI_ROUTES]
            if bad_rts:
                parser.error(f"Unknown --route values {bad_rts}; expected subset of {sorted(_VALID_CLI_ROUTES)}.")
        win = None if args.full_admission else (float(args.window_start), float(args.window_end))
        if win is not None and not (win[0] < win[1]):
            parser.error(f"--window-start ({win[0]}) must be strictly less than --window-end ({win[1]}).")
        if args.db == "mimic4":
            eng = connect_mimic4(args.dsn)
        else:
            if not args.data_dir:
                parser.error("--data-dir is required when --db nwicu")
            eng = connect_nwicu(args.data_dir)

        try:
            events = eng.extract_events(
                coh, args.drugs, window=win, index_col=args.index_col, id_col=args.id_col, hadm_col=args.hadm_col,
                exit_col=args.exit_col, route=route_arg, route_track=args.route_track,
                apply_clinical_priors=args.apply_clinical_priors,
                include_icu_pump=(not args.no_icu_pump), include_ed_pyxis=(not args.no_ed_pyxis),
                include_nwicu_confirmed=args.include_nwicu_confirmed,
            )
        finally:
            eng.close()

        rec = reconcile_cohort(coh, events, drugs=args.drugs, id_col=args.id_col, detailed=args.detailed)
        covs = [x.strip() for x in args.covariates.split(",") if x.strip()] if args.covariates else None
        qc = audit_exposure(
            rec, cohort_df=coh, outcome_col=args.outcome, covariates=covs,
            id_col=args.id_col, subject_id_col=args.subject_id_col,
            in_high_emar_era_col=args.in_high_emar_era_col,
            anchor_year_group_col=args.anchor_year_group_col,
            anchor_year_col=args.anchor_year_col, admittime_col=args.admittime_col,
        )

        out_dir = Path(args.out)
        out_dir.mkdir(parents=True, exist_ok=True)
        events.to_csv(out_dir / "events.csv", index=False)
        rec.to_csv(out_dir / "cohort_exposure.csv", index=False)
        qc.to_csv(out_dir / "qc_card.csv", index=False)
        print(f"Saved rx2mar outputs to {out_dir} (events={len(events):,}, cohort_rows={len(rec):,})")
        print(qc.to_string(index=False))
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
