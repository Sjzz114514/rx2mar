"""
rx2mar High-Level User-Facing Reconciliation & Auditing Engine (v2.1.4 — Audit-Hardened).

Research-oriented inpatient EHR medication exposure reconciliation and ascertainment auditing
framework across MIMIC-IV (PostgreSQL), NWICU (CSV/gz), and in-memory DataFrames.
"""
from __future__ import annotations

import math
import re
import uuid
import warnings
from importlib import resources
from io import StringIO
from pathlib import Path
from typing import Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from .audit import classify_route_qc_tier
from .episodes import classify_five_states
from .ontology import (
    TRUNCATED_TYPO_MAP,
    DrugOntologyV2,
    clean_formulary_token,
    classify_clinical_role,
    resolve_route_dual_track,
)

_PKG_ROOT = Path(__file__).resolve().parents[2]
_NON_THERAPEUTIC_ROLES = frozenset({
    "flush_circuit",
    "carrier_tpn_additive",
    "pre_admission",
    "blinded_study_drug",
})
_UNRESOLVED_ROUTES = frozenset({
    "parenteral_unspecified",
    "unresolved_ambiguous",
    "unresolved_orphan",
    "ambiguous_detail_conflict",
})

# Preserve formulation-distinct tokens so formulation-level route rescue fires BEFORE parent expansion
_PRESERVE_FORMULATIONS = frozenset({
    "potassium_chloride",
    "sodium_chloride",
    "calcium_chloride",
    "calcium_gluconate",
    "calcium_carbonate",
    "magnesium_sulfate",
    "sodium_bicarbonate",
    "sodium_citrate",
    "ferrous_sulfate",
    "docusate_sodium",
    "methylprednisolone_sodium_succ",
    "heparin_sodium",
    "insulin_glargine",
    "insulin_lispro",
    "insulin_aspart",
    "insulin_detemir",
    "insulin_degludec",
    "insulin_glulisine",
    "insulin_regular",
    "insulin_human_regular",
    "insulin_nph",
    "insulin_human_nph",
    "insulin_isophane",
    "fentanyl_citrate",
})

_INSULIN_CONC_SUFFIX_RE = re.compile(r"(?:[\s_-]+(?:u-?\d+|nf|conc))+$", re.I)

_NWICU_SALT_SUFFIX_RE = re.compile(
    r"(?:[\s_-]+(?:bitartrate|hydrochloride|hcl|sodium|potassium|sulfate|phosphate|"
    r"acetate|tartrate|mesylate|maleate|fumarate|besylate|bromide|lactate|succinate|"
    r"disodium|tromethamine|dipivoxil|porcine))+$",
    re.I,
)

_SALT_ABBREV_MAP: dict[str, str] = {
    "sod": "na", "sodium": "na", "na": "na",
    "pot": "k", "potassium": "k", "k": "k",
    "phos": "phos", "phosphate": "phos",
    "succ": "succ", "suc": "succ", "succinate": "succ",
    "sulf": "sulf", "sulfate": "sulf",
    "chlor": "cl", "chloride": "cl", "cl": "cl",
    "acet": "acet", "acetate": "acet",
    "tart": "tart", "tartrate": "tart",
    "cit": "cit", "citrate": "cit",
    "gluc": "gluc", "gluconate": "gluc",
    "bicarb": "bicarb", "bicarbonate": "bicarb",
    "hcl": "hcl", "hydrochloride": "hcl",
    "calc": "ca", "calcium": "ca", "ca": "ca",
    "mag": "mg", "magnesium": "mg", "mg": "mg",
    "lact": "lact", "lactate": "lact",
    "fumar": "fumar", "fumarate": "fumar",
    "male": "male", "maleate": "male",
    "mesyl": "mesyl", "mesylate": "mesyl",
    "besyl": "besyl", "besylate": "besyl",
    "brom": "br", "bromide": "br",
    "disod": "disod", "disodium": "disod",
    "dipiv": "dipiv", "dipivoxil": "dipiv",
    "trometh": "trometh", "tromethamine": "trometh",
}


def _salt_canon_key(tok: str) -> str:
    parts = [p for p in re.split(r"[_/\-\s]+", str(tok).lower().strip()) if p]
    return "_".join(_SALT_ABBREV_MAP.get(p, p) for p in parts)

_EVENT_OUTPUT_COLS = [
    "cohort_id",
    "drug",
    "source_clean_tok",
    "channel",
    "is_verified_admin",
    "is_rx_order",
    "has_linked_upstream_order",
    "event_time",
    "event_end_time",
    "effective_event_end_time",
    "rel_hr",
    "within_window_start_hr",
    "carried_in_before_window",
    "route_literal_source",
    "route_evidence_source",
    "route_raw",
    "route_resolved",
    "route_track_used",
    "raw_label",
    "dose_val",
    "dose_unit",
    "dose_conflict_flag",
]


def _resolve_resource_path(filename: str) -> Path:
    try:
        pkg_ref = resources.files("rx2mar").joinpath("data", filename)
        if pkg_ref.is_file():
            return Path(str(pkg_ref))
    except Exception:
        pass
    fallback = _PKG_ROOT / "configs" / filename
    if fallback.exists():
        return fallback
    raise FileNotFoundError(f"Required rx2mar resource '{filename}' not found in package data or {fallback}")


def _load_ontology() -> DrugOntologyV2:
    return DrugOntologyV2.from_file(_resolve_resource_path("drug_ontology_v2.json"))


def _load_atlas_df(atlas_path: Optional[Union[str, Path]] = None) -> pd.DataFrame:
    if atlas_path:
        return pd.read_csv(Path(atlas_path))
    try:
        path = _resolve_resource_path("formulary_risk_atlas_v214.csv")
    except FileNotFoundError:
        path = _resolve_resource_path("formulary_risk_atlas_v212.csv")
    return pd.read_csv(path)


_ATLAS_CANONICAL_TOKENS_CACHE: Optional[frozenset[str]] = None
_ATLAS_SALT_LOOKUP_CACHE: Optional[dict[str, str]] = None


def _get_atlas_canonical_tokens() -> frozenset[str]:
    global _ATLAS_CANONICAL_TOKENS_CACHE
    if _ATLAS_CANONICAL_TOKENS_CACHE is None:
        try:
            df_a = _load_atlas_df()
            _ATLAS_CANONICAL_TOKENS_CACHE = frozenset(df_a["clean_tok"].dropna().astype(str).str.lower().str.strip())
        except Exception:
            _ATLAS_CANONICAL_TOKENS_CACHE = frozenset()
    return _ATLAS_CANONICAL_TOKENS_CACHE


def _get_atlas_salt_lookup() -> dict[str, str]:
    """Map salt-abbreviation-normalized keys -> highest-volume canonical atlas token ( systematically!)."""
    global _ATLAS_SALT_LOOKUP_CACHE
    if _ATLAS_SALT_LOOKUP_CACHE is None:
        lookup: dict[str, str] = {}
        try:
            df_a = _load_atlas_df()
            sort_cols = ["m4_n_adm_any", "clean_tok"] if "m4_n_adm_any" in df_a.columns else ["clean_tok"]
            asc = [False, True] if len(sort_cols) == 2 else [True]
            for r in df_a.sort_values(sort_cols, ascending=asc).itertuples(index=False):
                t = str(r.clean_tok).lower().strip()
                k = _salt_canon_key(t)
                if k and k not in lookup:
                    lookup[k] = t
        except Exception:
            pass
        _ATLAS_SALT_LOOKUP_CACHE = lookup
    return _ATLAS_SALT_LOOKUP_CACHE


def _canonicalize_to_atlas_salt(tok: Optional[str]) -> Optional[str]:
    """If `tok` is not an exact atlas/preserved token, normalize concentration suffixes (e.g. U-100) and salt abbreviations."""
    if tok is None or (isinstance(tok, float) and np.isnan(tok)):
        return None
    t = str(tok).lower().strip()
    if not t:
        return None
    preserved = _get_atlas_canonical_tokens() | _PRESERVE_FORMULATIONS
    if t in preserved:
        return t
    t_norm = t.replace("/", "-") if ("-" in t or "/" in t) else t
    if t_norm in preserved:
        return t_norm
    # Strip trailing insulin concentration / non-formulary suffixes ONLY when base matches a preserved/atlas token
    # ( insulin_aspart_u-100 cross-vendor parity without ever matching insulin_syringe_u-100!)
    t_base = _INSULIN_CONC_SUFFIX_RE.sub("", t_norm).strip("_-/")
    if t_base and t_base != t_norm:
        if t_base in preserved:
            return t_base
        mapped_base = _get_atlas_salt_lookup().get(_salt_canon_key(t_base))
        if mapped_base is not None:
            return mapped_base
    mapped = _get_atlas_salt_lookup().get(_salt_canon_key(t))
    if mapped is not None:
        return mapped
    return t


def clean_nwicu_drug_token(raw_label: Optional[str]) -> Optional[str]:
    """
    Normalize verbose Epic/NWICU drug labels while preserving ALL atlas-recognized tokens and
    distinct clinical formulations via generalized salt-abbreviation equivalence
    (e.g., 'D5 1/2NS' -> 'd5_1/2ns', 'HYDROCORTISONE SOD SUCC (PF)' -> 'hydrocortisone_na_succ',
    'DEXAMETHASONE SODIUM PHOSPHATE 4 MG/ML' -> 'dexamethasone_sod_phosphate',
    'INSULIN GLARGINE 100 UNIT/ML' -> 'insulin_glargine', 'NOREPINEPHRINE BITARTRATE-D5W' -> 'norepinephrine'). & !
    """
    if raw_label is None or pd.isna(raw_label):
        return None
    txt = str(raw_label).strip()
    if not txt:
        return None

    preserved = _get_atlas_canonical_tokens() | _PRESERVE_FORMULATIONS
    salt_lookup = _get_atlas_salt_lookup()

    # Step 1: Preserve recognized full-label atlas tokens BEFORE splitting at digits (e.g. 'D5 1/2NS', '23.4% Sodium Chloride')
    full_tok = clean_formulary_token(txt)
    if full_tok is not None:
        full_norm = full_tok.replace("/", "-") if ("-" in full_tok or "/" in full_tok) else full_tok
        if full_norm in preserved:
            return full_norm
        if full_tok in preserved:
            return full_tok

    base = re.split(
        r"(?:\s+(?:\d|u-\d+\b|in\s+0\.|in\s+5\s*%|in\s+water|in\s+d5|in\s+dextrose|in\s+nacl|in\s+sodium|"
        r"bolus\s+from|oral|iv\b|subq|inj\b|topical|ophth)|"
        r"\s*(?:\(pf\)|\(porcine\)|\(bulk\))|"
        r"-dextrs\b|-dextrose\b|-d5w\b|-ns\b|-nacl\b|-iso-?osm)",
        txt,
        maxsplit=1,
        flags=re.I,
    )[0].strip(" -/,()")
    b_low = re.sub(r"\s+", " ", base.lower()).strip()
    # Strictly word-bounded prefix rules so malformed suffixes (e.g. 'methylprednisolonexyz') NEVER falsely match
    if re.match(r"^piperacillin[-/\s]+tazobactam(?:\b|\s|$)", b_low):
        return "piperacillin-tazobactam"
    if re.match(r"^methylprednisolone(?:\b|\s|$)", b_low):
        if re.search(r"\bsod(?:ium)?\s+suc", b_low):
            return "methylprednisolone_sodium_succ"
        return "methylprednisolone"
    if re.match(r"^potassium\s+chloride(?:\b|\s|$)", b_low):
        return "potassium_chloride"
    if re.match(r"^magnesium\s+sulfate(?:\b|\s|$)", b_low):
        return "magnesium_sulfate"

    tok = clean_formulary_token(base)
    if tok is None:
        return full_tok
    tok_norm = tok.replace("/", "-") if ("-" in tok or "/" in tok) else tok

    # Step 2: Exact atlas/preserved match FIRST (never overwrite exact tokens like insulin_glargine or dexamethasone_sod_phos!)
    if tok in preserved:
        return tok
    if tok_norm in preserved:
        return tok_norm

    # Step 3: Generalized salt-abbreviation canonical match across ALL 708 atlas tokens (fixes hydrocortisone_na_succ,
    # dexamethasone_sod_phosphate, methylprednisolone_sodium_succ, etc. systematically!)
    skey_hit = salt_lookup.get(_salt_canon_key(tok_norm))
    if skey_hit is not None:
        return skey_hit

    stripped = _NWICU_SALT_SUFFIX_RE.sub("", tok_norm).strip("_-/")
    if stripped and len(stripped) >= 4:
        return stripped
    return tok_norm


def _normalize_drug_query(
    drugs: Union[str, Sequence[str]],
    atlas: Optional[pd.DataFrame] = None,
    *,
    allow_overlapping_queries: bool = False,
) -> dict[str, set[str]]:
    """
    Map user-requested drug names to matching canonical formulary tokens.
    Enforces query-order invariance & combo punctuation symmetry (piperacillin-tazobactam / _ / /).
    """
    if isinstance(drugs, str):
        drug_list = [d.strip() for d in drugs.split(",") if d.strip()]
    else:
        drug_list = [str(d).strip() for d in drugs if str(d).strip()]
    if not drug_list:
        raise ValueError("`drugs` must contain at least one non-empty drug name.")

    if atlas is None:
        try:
            atlas = _load_atlas_df()
        except FileNotFoundError:
            atlas = None

    parent_map: dict[str, set[str]] = {}
    if atlas is not None and "ingredient_parent" in atlas.columns:
        for row in atlas[["clean_tok", "ingredient_parent"]].dropna().itertuples(index=False):
            p = str(row.ingredient_parent).lower().strip()
            t = str(row.clean_tok).lower().strip()
            for pk in {p, p.replace("-", "_"), p.replace("/", "-"), p.replace("_", "-")}:
                parent_map.setdefault(pk, set()).add(t)
            for tk in {t, t.replace("-", "_"), t.replace("/", "-"), t.replace("_", "-")}:
                parent_map.setdefault(tk, set()).add(t)
    # Ensure preserved NWICU insulin/fentanyl formulations also link under their parent ingredient!
    for pf_tok in _PRESERVE_FORMULATIONS:
        if pf_tok.startswith("insulin_"):
            parent_map.setdefault("insulin", set()).add(pf_tok)
        elif pf_tok == "fentanyl_citrate":
            parent_map.setdefault("fentanyl", set()).add(pf_tok)

    preserved = _get_atlas_canonical_tokens() | _PRESERVE_FORMULATIONS
    mapping: dict[str, set[str]] = {}
    for raw in drug_list:
        tok = (clean_formulary_token(raw) or raw.lower().replace(" ", "_")).lower().strip()
        canon_tok = _canonicalize_to_atlas_salt(tok) or tok
        # Symmetric NWICU salt stripping for non-preserved formulations (e.g., 'warfarin sodium' <-> 'warfarin')
        stripped_tok = None
        if canon_tok not in preserved:
            cand_strip = _NWICU_SALT_SUFFIX_RE.sub("", canon_tok).strip("_-/")
            if cand_strip and len(cand_strip) >= 4 and cand_strip != canon_tok:
                stripped_tok = _canonicalize_to_atlas_salt(cand_strip) or cand_strip
        base_set = {tok, canon_tok} | ({stripped_tok} if stripped_tok else set())
        variants = set()
        for b_item in base_set:
            variants |= {
                b_item,
                b_item.replace("/", "-"), b_item.replace("-", "/"),
                b_item.replace("-", "_"), b_item.replace("/", "_"),
            }
        matched = set()
        for cand in variants:
            matched |= set(parent_map.get(cand, set()))
            matched.add(cand)
        # Also include punctuation-normalized & salt-canonicalized siblings (fixes C06 & piperacilli symmetry!)
        extra = set()
        for m in matched:
            cm = _canonicalize_to_atlas_salt(m)
            if cm:
                extra.add(cm)
            if m not in preserved:
                ms = _NWICU_SALT_SUFFIX_RE.sub("", m).strip("_-/")
                if ms and len(ms) >= 4:
                    extra.add(ms)
            if "-" in m or "/" in m or "_" in m:
                extra |= {m.replace("-", "_"), m.replace("/", "-"), m.replace("-", "/")}
        matched |= extra
        out_key = stripped_tok if (stripped_tok and stripped_tok in preserved and tok not in preserved) else tok
        if out_key not in mapping:
            mapping[out_key] = matched

    if not allow_overlapping_queries and len(mapping) > 1:
        keys = list(mapping.keys())
        for i in range(len(keys)):
            for j in range(i + 1, len(keys)):
                overlap = mapping[keys[i]] & mapping[keys[j]]
                if overlap:
                    raise ValueError(
                        f"Overlapping drug queries detected: '{keys[i]}' and '{keys[j]}' share tokens {sorted(overlap)}. "
                        f"Query either the parent ingredient alone or pass allow_overlapping_queries=True."
                    )
    return mapping


def _build_complete_prefilter_stems(target_tokens: set[str]) -> Optional[list[str]]:
    """
    Build a guaranteed-superset prefilter stem list.
    Returns None (disabling SQL/CSV LIKE prefilter -> full safe scan) whenever ANY requested
    token has a first component < 3 chars (e.g., d5_1/2ns, na_phos, k_phos, 23_4_sodium_chloride)
    so completeness can NEVER be violated.
    """
    rev_trunc: dict[str, set[str]] = {}
    for raw_k, canon_v in TRUNCATED_TYPO_MAP.items():
        for key_v in {canon_v.lower(), canon_v.lower().replace("_", "-"), canon_v.lower().replace("-", "_")}:
            rev_trunc.setdefault(key_v, set()).add(raw_k.lower())
    rev_salt: dict[str, set[str]] = {}
    for raw_s, canon_s in _SALT_ABBREV_MAP.items():
        rev_salt.setdefault(canon_s.lower(), set()).add(raw_s.lower())

    stems: set[str] = set()
    for t in target_tokens:
        tl = t.lower().strip()
        if not tl:
            return None
        parts = [p for p in re.split(r"[_\-/\s]+", tl) if p]
        if not parts or len(parts[0]) < 3:
            # Cannot guarantee a safe >=3-char literal stem (e.g., d5, na, k, 23) -> disable prefilter!
            return None
        stems.add(parts[0])
        # Check reverse salt aliases on the leading word (e.g., 'magnesium' <-> 'mg' < 3 chars -> disable prefilter! C06)
        salt_c = _SALT_ABBREV_MAP.get(parts[0])
        if salt_c is not None:
            for s_alias in rev_salt.get(salt_c, set()):
                if len(s_alias) < 3:
                    return None
                stems.add(s_alias)
        for key in {tl, parts[0], tl.replace("-", "_"), tl.replace("/", "_"), tl.replace("_", "-")}:
            for raw_alias in rev_trunc.get(key, set()):
                if len(raw_alias) < 3:
                    return None
                stems.add(raw_alias)
    return sorted(stems) if stems else None


def _escape_like_literal(s: str) -> str:
    return s.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_")


# ==============================================================================
# STEP 0: Offline Descriptive Formulary Atlas Screener (708 MIMIC-IV Tokens)
# ==============================================================================

def screen_drug_risk(
    drugs: Optional[Union[str, Sequence[str]]] = None,
    *,
    triage_band: Optional[str] = None,
    dual_hospital_same_dir_only: bool = False,
    dual_hospital_any_dir_only: bool = False,
    domain: Optional[str] = None,
    include_sparse_aliases: bool = False,
    top_n: Optional[int] = None,
    atlas_path: Optional[Union[str, Path]] = None,
) -> pd.DataFrame:
    if top_n is not None and int(top_n) <= 0:
        raise ValueError(f"`top_n` must be a positive integer, got {top_n}")
    df = _load_atlas_df(atlas_path)

    unmatched_queries: list[str] = []
    match_type_map: dict[int, str] = {}
    if drugs is not None:
        raw_list = [d.strip() for d in drugs.split(",") if d.strip()] if isinstance(drugs, str) else [str(d).strip() for d in drugs if str(d).strip()]
        qmap = _normalize_drug_query(raw_list, atlas=df, allow_overlapping_queries=True)

        matched_idx = set()
        must_keep_idx = set()
        exact_keys = set(qmap.keys())
        tok_col = df["clean_tok"].astype(str).str.lower()
        par_col = df["ingredient_parent"].astype(str).str.lower()
        seen_unmatched: set[str] = set()
        for raw_q in raw_list:
            q_raw_key = (clean_formulary_token(raw_q) or raw_q.lower().replace(" ", "_")).lower().strip()
            tok_set = qmap.get(q_raw_key, set())
            if not tok_set:
                for qk, qs in qmap.items():
                    if q_raw_key in qs:
                        tok_set = qs
                        break
            m_exact = tok_col.isin(tok_set) | par_col.isin(tok_set)
            if m_exact.any():
                idxs = df.index[m_exact].tolist()
                matched_idx.update(idxs)
                for ii in idxs:
                    match_type_map[ii] = "exact"
                # Ensure each query retains at least one row even under sparse-alias filtering
                sub_q = df.loc[idxs]
                q_main = (
                    sub_q["clean_tok"].astype(str).str.lower().isin(exact_keys | {q_raw_key})
                    | (sub_q["precision_tier"].astype(str).str.startswith(("Tier1", "Tier2")) & sub_q["m4_r1_pct"].notna())
                )
                if q_main.any():
                    must_keep_idx.update(sub_q.index[q_main].tolist())
                else:
                    must_keep_idx.update(idxs)
            else:
                m_sub = tok_col.str.contains(re.escape(raw_q.lower()), regex=True)
                if m_sub.any():
                    idxs = df.index[m_sub].tolist()
                    matched_idx.update(idxs)
                    must_keep_idx.update(idxs)
                    for ii in idxs:
                        match_type_map.setdefault(ii, "substring_suggestion")
                elif raw_q not in seen_unmatched:
                    seen_unmatched.add(raw_q)
                    unmatched_queries.append(raw_q)

        df = df.loc[sorted(matched_idx)].copy()
        if not df.empty:
            df["match_type"] = [match_type_map.get(i, "exact") for i in df.index]
        if not df.empty and not include_sparse_aliases:
            keep_main = df.index.isin(must_keep_idx)
            if keep_main.any():
                df = df.loc[keep_main].copy()
        if not df.empty:
            df["_exact_hit"] = (df["match_type"] == "exact").astype(int)
            df = df.sort_values(["_exact_hit", "m4_n_adm_any"], ascending=[False, False]).drop(columns=["_exact_hit"])
    else:
        df["match_type"] = "atlas_scan"

    if dual_hospital_same_dir_only:
        df = df[df["dual_hosp_same_dir_ge20"] == True].copy()
    if dual_hospital_any_dir_only:
        df = df[df["dual_hosp_any_dir_ge20"] == True].copy()
    if triage_band is not None:
        tb = triage_band.strip().lower()
        df = df[df["m4_triage_heuristic"].astype(str).str.lower().str.startswith(tb)].copy()
    if domain is not None:
        df = df[df["formulary_domain"].astype(str).str.lower() == domain.strip().lower()].copy()

    def _note(row) -> str:
        band = str(row["m4_triage_heuristic"])
        r1f = bool(row.get("m4_r1_ge20_flag", False))
        r2f = bool(row.get("m4_r2_ge20_flag", False))
        if band.startswith("High_Discordance") or r1f or r2f:
            return "Triage: High empirical discordance — reconcile via engine.extract_events() and run Rx-vs-Admin sensitivity."
        if band.startswith("Moderate_Discordance"):
            return "Triage: Moderate empirical discordance — reconcile via engine.extract_events() and check timing/route."
        if band.startswith(("Low_Discordance", "VeryLow_Discordance")):
            return "Triage: Lower empirical discordance — still verify calendar era (>=2017) and NWICU Applied-only status."
        return "Triage: Sparse or unassessed support — inspect directly in study cohort."

    if not df.empty:
        df["operational_guidance"] = df.apply(_note, axis=1)
    else:
        df["operational_guidance"] = pd.Series(dtype=str)

    cols = [
        "clean_tok", "match_type", "drug_zh", "who_atc_l1", "formulary_domain", "precision_tier",
        "m4_p_pos", "m4_kappa", "m4_triage_heuristic",
        "m4_n_adm_rx_act", "m4_n_adm_admin", "m4_r1_pct", "m4_r2_pct",
        "m4_r1_ge20_flag", "m4_r2_ge20_flag",
        "nw_support_status", "nw_p_pos", "nw_triage_heuristic",
        "nw_n_adm_rx", "nw_n_adm_admin", "nw_r1_pct", "nw_r2_pct",
        "dual_hosp_same_dir_ge20", "dual_hosp_any_dir_ge20",
        "qc_badge", "observed_workflow_features", "operational_guidance",
    ]
    out = df[[c for c in cols if c in df.columns]].reset_index(drop=True)
    if top_n is not None:
        out = out.head(int(top_n)).copy()
    out.attrs["unmatched_queries"] = unmatched_queries
    return out


# ==============================================================================
# STEP 1: Multi-Channel Medication Event Extractor
# ==============================================================================

class Rx2MarEngine:
    """Multi-table inpatient EHR medication reconciliation engine."""

    def __init__(
        self,
        backend: str,
        *,
        conn=None,
        owns_conn: bool = False,
        data_dir: Optional[Path] = None,
        frames: Optional[dict[str, Optional[pd.DataFrame]]] = None,
        db_type: str = "mimic4",
    ):
        db_low = db_type.lower().strip()
        if db_low not in {"mimic4", "nwicu"}:
            raise ValueError(f"Unsupported db_type='{db_type}'; expected 'mimic4' or 'nwicu'.")
        self.backend = backend
        self.conn = conn
        self._owns_conn = bool(owns_conn)
        self.data_dir = Path(data_dir) if data_dir is not None else None
        self.frames = frames or {}
        self.db_type = db_low
        self.ont = _load_ontology()
        try:
            self.atlas = _load_atlas_df()
        except FileNotFoundError:
            self.atlas = None

    def close(self) -> None:
        if self._owns_conn and self.conn is not None:
            self.conn.close()
            self.conn = None

    @classmethod
    def from_dataframes(
        cls,
        prescriptions: pd.DataFrame,
        emar: pd.DataFrame,
        *,
        inputevents: Optional[pd.DataFrame] = None,
        ed_pyxis: Optional[pd.DataFrame] = None,
        pharmacy: Optional[pd.DataFrame] = None,
        db_type: str = "mimic4",
    ) -> "Rx2MarEngine":
        return cls(
            backend="dataframes",
            frames={
                "prescriptions": prescriptions,
                "emar": emar,
                "inputevents": inputevents,
                "ed_pyxis": ed_pyxis,
                "pharmacy": pharmacy,
            },
            db_type=db_type,
        )

    def _empty_events_frame(self, id_col: str, removed_by_route: int = 0) -> pd.DataFrame:
        cols = [id_col if c == "cohort_id" else c for c in _EVENT_OUTPUT_COLS]
        empty = pd.DataFrame(columns=cols)
        empty.attrs["n_events_removed_by_route_filter"] = int(removed_by_route)
        return empty

    def _resolve_routes_and_filter(
        self,
        df: pd.DataFrame,
        *,
        id_col: str,
        route: Optional[Union[str, Sequence[str]]],
        route_track: str,
        apply_clinical_priors: bool,
    ) -> pd.DataFrame:
        rt_low = route_track.lower().strip()
        if rt_low not in {"track1", "track2a"}:
            raise ValueError(f"Invalid route_track='{route_track}'; expected 'track1' or 'track2a'.")
        if df.empty:
            return self._empty_events_frame(id_col, removed_by_route=0)

        raw_routes = []
        res_routes = []
        tracks = []
        for r in df.itertuples(index=False):
            # Honor pre-resolved linked-Rx quarantine role before route classification
            pre_q = getattr(r, "src_linked_quarantine_role", "")
            if pre_q and str(pre_q) in _NON_THERAPEUTIC_ROLES:
                raw_routes.append(str(pre_q))
                res_routes.append(str(pre_q))
                tracks.append("l1_linked_rx_quarantined")
                continue
            lit_rt = getattr(r, "route_literal_source", None)
            all_rts = getattr(r, "src_all_routes", None)
            if lit_rt == "ambiguous_detail_conflict":
                # ALWAYS run L1 quarantine BEFORE handling route conflict (fixes C01 bypass!)
                role = classify_clinical_role(
                    drug_name=getattr(r, "raw_label", None),
                    route_str=(all_rts if (all_rts is not None and str(all_rts).strip()) else None),
                    product_desc=getattr(r, "src_prod_desc", None),
                    drug_type=getattr(r, "src_drug_type", None),
                    admin_type=getattr(r, "src_admin_type", None),
                    icu_ordercat=getattr(r, "src_icu_ordercat", None),
                )
                if role != "therapeutic":
                    raw_routes.append(role)
                    res_routes.append(role)
                    tracks.append("l1_quarantined")
                    continue
                raw_routes.append("ambiguous_detail_conflict")
                res_routes.append("ambiguous_detail_conflict")
                tracks.append("detail_route_conflict")
                continue
            r_raw, r_res, trk, _ = resolve_route_dual_track(
                lit_rt,
                product_desc=getattr(r, "src_prod_desc", None),
                drug_name=getattr(r, "raw_label", None),
                source_is_icu_inputevents=(r.channel == "icu_pump"),
                icu_ordercat=getattr(r, "src_icu_ordercat", None),
                drug_type=getattr(r, "src_drug_type", None),
                admin_type=getattr(r, "src_admin_type", None),
                canonical_token=getattr(r, "source_clean_tok", r.drug),
                apply_clinical_priors=apply_clinical_priors,
            )
            raw_routes.append(r_raw)
            res_routes.append(r_res)
            tracks.append(trk)

        out = df.copy()
        out["route_raw"] = raw_routes
        out["route_resolved"] = res_routes
        out["route_track_used"] = tracks

        out = out[~out["route_raw"].isin(_NON_THERAPEUTIC_ROLES)].copy()
        if out.empty:
            return self._empty_events_frame(id_col, removed_by_route=0)

        n_removed = 0
        if route is not None:
            allowed = {route.lower().strip()} if isinstance(route, str) else {str(x).lower().strip() for x in route}
            col_use = "route_raw" if rt_low == "track1" else "route_resolved"
            n_before = len(out)
            out = out[out[col_use].isin(allowed)].copy()
            n_removed = int(n_before - len(out))
            if out.empty:
                return self._empty_events_frame(id_col, removed_by_route=n_removed)

        out.attrs["n_events_removed_by_route_filter"] = n_removed
        return out

    def _apply_effective_window_and_exit(
        self,
        df: pd.DataFrame,
        coh: pd.DataFrame,
        *,
        id_col: str,
        index_col: str,
        exit_col: Optional[str],
        window: Optional[Tuple[float, float]],
    ) -> pd.DataFrame:
        if df.empty:
            return df

        merge_cols = [id_col, index_col] + ([exit_col] if exit_col else [])
        w = df.merge(coh[merge_cols], on=id_col, how="inner").copy()
        w["event_time"] = pd.to_datetime(w["event_time"])
        w["idx_t"] = pd.to_datetime(w[index_col])
        idx_tz = w["idx_t"].dt.tz
        ev_tz = w["event_time"].dt.tz
        if (idx_tz is None) != (ev_tz is None):
            raise ValueError(
                f"Mixed timezone-aware and timezone-naive timestamps between index_col ({idx_tz}) and event_time ({ev_tz}); "
                "normalize all timestamps to a single timezone basis."
            )
        if w["event_end_time"].isna().all():
            w["event_end_time"] = pd.Series(pd.NaT, index=w.index, dtype=w["event_time"].dtype)
        else:
            w["event_end_time"] = pd.to_datetime(w["event_end_time"])
            end_tz = w["event_end_time"].dt.tz
            if (idx_tz is None) != (end_tz is None):
                raise ValueError(
                    f"Mixed timezone-aware and timezone-naive timestamps between index_col ({idx_tz}) and event_end_time ({end_tz})."
                )
        is_interval = w["channel"].isin({"rx_order", "icu_pump", "upstream_pharmacy_order"})

        w = w[w["event_time"].notna()].copy()
        w = w[(~is_interval) | w["event_end_time"].isna() | (w["event_end_time"] >= w["event_time"])].copy()
        if w.empty:
            return w

        if window is not None:
            win_lo = w["idx_t"] + pd.to_timedelta(float(window[0]), unit="h")
            win_hi = w["idx_t"] + pd.to_timedelta(float(window[1]), unit="h")
        else:
            tz = w["idx_t"].dt.tz
            lo_sent = pd.Timestamp("1678-01-01", tz=tz) if tz is not None else pd.Timestamp.min
            hi_sent = pd.Timestamp("2262-01-01", tz=tz) if tz is not None else pd.Timestamp.max
            win_lo = pd.Series(lo_sent, index=w.index)
            win_hi = pd.Series(hi_sent, index=w.index)

        if exit_col is not None:
            if w[exit_col].isna().all():
                ex_t = pd.Series(pd.NaT, index=w.index, dtype=w["idx_t"].dtype)
            else:
                ex_t = pd.to_datetime(w[exit_col])
                if (idx_tz is None) != (ex_t.dt.tz is None):
                    raise ValueError(
                        f"Mixed timezone-aware and timezone-naive timestamps between index_col ({idx_tz}) and exit_col ({ex_t.dt.tz})."
                    )
            if window is not None:
                w = w[ex_t.isna() | (ex_t >= win_lo)].copy()
                if w.empty:
                    return w
                ex_t = ex_t.loc[w.index]
                win_lo = w["idx_t"] + pd.to_timedelta(float(window[0]), unit="h")
                win_hi = w["idx_t"] + pd.to_timedelta(float(window[1]), unit="h")
            eff_hi = win_hi.where(ex_t.isna() | (win_hi <= ex_t), ex_t)
        else:
            ex_t = None
            eff_hi = win_hi

        is_int = w["channel"].isin({"rx_order", "icu_pump", "upstream_pharmacy_order"})
        pt_ok = (~is_int) & (w["event_time"] >= win_lo) & (w["event_time"] < win_hi)
        if ex_t is not None:
            pt_ok = pt_ok & (ex_t.isna() | (w["event_time"] <= ex_t))

        L = w["event_time"].where(w["event_time"] >= win_lo, win_lo)
        U = eff_hi.where(w["event_end_time"].isna() | (eff_hi <= w["event_end_time"]), w["event_end_time"])
        int_ok = is_int & (w["event_time"] < win_hi) & (L <= U)

        keep = pt_ok | int_ok
        w = w[keep].copy()
        if w.empty:
            return w
        w["effective_event_end_time"] = U.loc[w.index].where(is_int.loc[w.index], w["event_time"])

        w["rel_hr"] = (w["event_time"] - w["idx_t"]).dt.total_seconds() / 3600.0
        if window is not None:
            w["carried_in_before_window"] = w["rel_hr"] < float(window[0])
            w["within_window_start_hr"] = np.maximum(w["rel_hr"], float(window[0]))
        else:
            w["carried_in_before_window"] = False
            w["within_window_start_hr"] = w["rel_hr"]
        return w

    def _expand_token_matches(self, df: pd.DataFrame, qmap: dict[str, set[str]]) -> pd.DataFrame:
        if df.empty:
            return df
        # Normalize non-atlas salt spellings (e.g., MIMIC 'dexamethasone_sodium_phosphate' -> 'dexamethasone_sod_phosphate')
        # so MIMIC-IV and NWICU backends achieve 100% symmetric cross-vendor formulation matching!
        out = df.copy()
        out["source_clean_tok"] = out["source_clean_tok"].map(_canonicalize_to_atlas_salt)
        pairs = []
        for q_key, tok_set in qmap.items():
            for t in tok_set:
                pairs.append((t, q_key))
        map_df = pd.DataFrame(pairs, columns=["source_clean_tok", "drug"]).drop_duplicates()
        return out.drop(columns=["drug"], errors="ignore").merge(map_df, on="source_clean_tok", how="inner")

    def extract_events(
        self,
        cohort_df: pd.DataFrame,
        drugs: Union[str, Sequence[str]],
        *,
        window: Optional[Tuple[float, float]] = (-6.0, 24.0),
        index_col: str = "admittime",
        id_col: str = "hadm_id",
        hadm_col: str = "hadm_id",
        stay_id_col: Optional[str] = None,
        exit_col: Optional[str] = None,
        route: Optional[Union[str, Sequence[str]]] = None,
        route_track: str = "track2a",
        apply_clinical_priors: bool = False,
        include_icu_pump: bool = True,
        include_ed_pyxis: bool = True,
        include_upstream_pharmacy: bool = True,
        include_nwicu_confirmed: bool = False,
        missing_icu_endtime: str = "point",
        allow_overlapping_queries: bool = False,
    ) -> pd.DataFrame:
        if missing_icu_endtime not in {"point", "exclude", "open"}:
            raise ValueError(f"missing_icu_endtime must be one of 'point', 'exclude', 'open'; got {missing_icu_endtime!r}")
        for req_c in [id_col, hadm_col, index_col]:
            if req_c not in cohort_df.columns:
                raise ValueError(f"cohort_df is missing required column '{req_c}'")
        if stay_id_col is not None and stay_id_col not in cohort_df.columns:
            raise ValueError(f"Requested stay_id_col='{stay_id_col}' not found in cohort_df")
        if exit_col is not None and exit_col not in cohort_df.columns:
            raise ValueError(f"Requested exit_col='{exit_col}' not found in cohort_df")
        if cohort_df[id_col].isna().any() or cohort_df[hadm_col].isna().any():
            raise ValueError(f"cohort_df contains null values in '{id_col}' or '{hadm_col}'")
        if cohort_df[id_col].duplicated().any():
            raise ValueError(
                f"Duplicate values detected in id_col='{id_col}'. Provide a unique row/stay identifier "
                f"(e.g., id_col='stay_id', hadm_col='hadm_id')."
            )
        if window is not None:
            w_lo, w_hi = float(window[0]), float(window[1])
            if not (math.isfinite(w_lo) and math.isfinite(w_hi) and w_lo < w_hi):
                raise ValueError(f"window must be finite with start < end, got {window}")
            window = (w_lo, w_hi)

        eff_stay_col = stay_id_col if stay_id_col is not None else ("stay_id" if id_col == "stay_id" else None)
        keep_c = list(dict.fromkeys([id_col, hadm_col, index_col] + ([eff_stay_col] if eff_stay_col else []) + ([exit_col] if exit_col else [])))
        coh = cohort_df[keep_c].copy().reset_index(drop=True)
        coh[index_col] = pd.to_datetime(coh[index_col])
        if coh[index_col].isna().any():
            raise ValueError(f"cohort_df contains unparseable/null timestamps in index_col='{index_col}'")
        if exit_col is not None:
            if coh[exit_col].isna().all():
                coh[exit_col] = pd.Series(pd.NaT, index=coh.index, dtype=coh[index_col].dtype)
            else:
                coh[exit_col] = pd.to_datetime(coh[exit_col])

        qmap = _normalize_drug_query(drugs, atlas=self.atlas, allow_overlapping_queries=allow_overlapping_queries)
        all_target_toks = set().union(*qmap.values())

        if self.backend == "mimic4_postgres":
            raw_ev = self._extract_mimic4_postgres(
                coh, qmap, all_target_toks, window=window, index_col=index_col,
                id_col=id_col, hadm_col=hadm_col, stay_id_col=eff_stay_col,
                include_icu_pump=include_icu_pump, include_ed_pyxis=include_ed_pyxis,
                include_upstream_pharmacy=include_upstream_pharmacy,
                missing_icu_endtime=missing_icu_endtime,
            )
        elif self.backend == "nwicu_csv":
            raw_ev = self._extract_nwicu_csv(
                coh, qmap, all_target_toks, window=window, index_col=index_col,
                id_col=id_col, hadm_col=hadm_col, include_nwicu_confirmed=include_nwicu_confirmed,
            )
        elif self.backend == "dataframes":
            raw_ev = self._extract_dataframes(
                coh, qmap, all_target_toks, window=window, index_col=index_col,
                id_col=id_col, hadm_col=hadm_col, stay_id_col=eff_stay_col,
                include_icu_pump=include_icu_pump, include_ed_pyxis=include_ed_pyxis,
                include_upstream_pharmacy=include_upstream_pharmacy,
                include_nwicu_confirmed=include_nwicu_confirmed,
                missing_icu_endtime=missing_icu_endtime,
            )
        else:
            raise ValueError(f"Unsupported backend: {self.backend}")

        if raw_ev.empty:
            return self._empty_events_frame(id_col, removed_by_route=0)

        win_ev = self._apply_effective_window_and_exit(
            raw_ev, coh, id_col=id_col, index_col=index_col, exit_col=exit_col, window=window,
        )
        if win_ev.empty:
            return self._empty_events_frame(id_col, removed_by_route=0)

        clean_ev = self._resolve_routes_and_filter(
            win_ev, id_col=id_col, route=route, route_track=route_track,
            apply_clinical_priors=apply_clinical_priors,
        )
        n_rem = clean_ev.attrs.get("n_events_removed_by_route_filter", 0)
        if clean_ev.empty:
            return self._empty_events_frame(id_col, removed_by_route=n_rem)

        out_cols = [id_col if c == "cohort_id" else c for c in _EVENT_OUTPUT_COLS]
        clean_ev = clean_ev[out_cols].sort_values([id_col, "drug", "event_time", "channel", "source_clean_tok"]).reset_index(drop=True)
        clean_ev.attrs["n_events_removed_by_route_filter"] = n_rem
        return clean_ev

    def _extract_mimic4_postgres(
        self,
        coh: pd.DataFrame,
        qmap: dict[str, set[str]],
        all_target_toks: set[str],
        *,
        window: Optional[Tuple[float, float]],
        index_col: str,
        id_col: str,
        hadm_col: str,
        stay_id_col: Optional[str] = None,
        include_icu_pump: bool,
        include_ed_pyxis: bool,
        include_upstream_pharmacy: bool,
        missing_icu_endtime: str = "point",
    ) -> pd.DataFrame:
        """
        Fully parameterized MIMIC-IV Postgres extractor (v2.1.4):
          - ZERO SQL identifier interpolation (always aliases `cohort_key` and renames in pandas)
          - Rejects timezone-aware cohort index_col cleanly against naive MIMIC-IV TIMESTAMP tables
          - Consistent `missing_icu_endtime` ('point'|'exclude'|'open') across SQL and DataFrames
          - Inverted-order filter on `ph_asof` and causal `COALESCE(entertime, starttime)` on upstream pharmacy
          - Explicit `stay_id_col` support for ICU inputevents linkage
        """
        if coh[index_col].dt.tz is not None:
            raise ValueError(
                "MIMIC-IV PostgreSQL timestamps are timezone-naive; convert cohort index_col to naive timestamps "
                "(e.g., .dt.tz_localize(None)) before querying PostgreSQL."
            )
        tmp_tbl = f"rx2mar_coh_{uuid.uuid4().hex[:12]}"
        stems = _build_complete_prefilter_stems(all_target_toks)
        like_patterns = [f"%{_escape_like_literal(s)}%" for s in stems] if stems is not None else None

        cur = self.conn.cursor()
        try:
            if stay_id_col is not None:
                cur.execute(
                    f"CREATE TEMP TABLE {tmp_tbl} ("
                    f"cohort_key BIGINT, hadm_id BIGINT, stay_key BIGINT, idx_time TIMESTAMP"
                    f") ON COMMIT PRESERVE ROWS;"
                )
                buf = StringIO()
                coh[[id_col, hadm_col, stay_id_col, index_col]].to_csv(buf, index=False, header=False)
            else:
                cur.execute(
                    f"CREATE TEMP TABLE {tmp_tbl} ("
                    f"cohort_key BIGINT, hadm_id BIGINT, idx_time TIMESTAMP"
                    f") ON COMMIT PRESERVE ROWS;"
                )
                buf = StringIO()
                coh[[id_col, hadm_col, index_col]].to_csv(buf, index=False, header=False)
            buf.seek(0)
            cur.copy_from(buf, tmp_tbl, sep=",")
            cur.execute(f"CREATE INDEX idx_{tmp_tbl}_h ON pg_temp.{tmp_tbl}(hadm_id); ANALYZE pg_temp.{tmp_tbl};")
            if self._owns_conn:
                self.conn.commit()
        finally:
            cur.close()

        def _q(sql: str, params: list) -> pd.DataFrame:
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", category=UserWarning, message=".*SQLAlchemy.*")
                df_res = pd.read_sql(sql, self.conn, params=params)
            if "cohort_key" in df_res.columns:
                df_res = df_res.rename(columns={"cohort_key": id_col})
            return df_res

        if missing_icu_endtime == "point":
            icu_end_expr = "COALESCE(i.endtime, i.starttime)"
            icu_null_clause = ""
        elif missing_icu_endtime == "exclude":
            icu_end_expr = "i.endtime"
            icu_null_clause = "AND i.endtime IS NOT NULL"
        else:
            icu_end_expr = "i.endtime"
            icu_null_clause = ""

        if window is not None:
            w_lo, w_hi = float(window[0]), float(window[1])
            rx_win = "AND r.starttime < c.idx_time + (%s * INTERVAL '1 hour') AND (r.stoptime IS NULL OR r.stoptime >= c.idx_time + (%s * INTERVAL '1 hour'))"
            rx_w_params = [w_hi, w_lo]
            em_win = "AND e.charttime >= c.idx_time + (%s * INTERVAL '1 hour') AND e.charttime < c.idx_time + (%s * INTERVAL '1 hour')"
            em_w_params = [w_lo, w_hi]
            if missing_icu_endtime == "open":
                icu_win = "AND i.starttime < c.idx_time + (%s * INTERVAL '1 hour') AND (i.endtime IS NULL OR i.endtime >= c.idx_time + (%s * INTERVAL '1 hour'))"
            else:
                icu_win = f"AND i.starttime < c.idx_time + (%s * INTERVAL '1 hour') AND {icu_end_expr} >= c.idx_time + (%s * INTERVAL '1 hour')"
            icu_w_params = [w_hi, w_lo]
            pyx_win = "AND p.charttime >= c.idx_time + (%s * INTERVAL '1 hour') AND p.charttime < c.idx_time + (%s * INTERVAL '1 hour')"
            pyx_w_params = [w_lo, w_hi]
            ph_win = "AND COALESCE(ph.entertime, ph.starttime) < c.idx_time + (%s * INTERVAL '1 hour') AND (ph.stoptime IS NULL OR ph.stoptime >= c.idx_time + (%s * INTERVAL '1 hour'))"
            ph_w_params = [w_hi, w_lo]
        else:
            rx_win = em_win = icu_win = pyx_win = ph_win = ""
            rx_w_params = em_w_params = icu_w_params = pyx_w_params = ph_w_params = []

        def _like_clause(col_expr: str) -> tuple[str, list]:
            if like_patterns is None:
                return "", []
            return f"AND LOWER({col_expr}) LIKE ANY(%s)", [like_patterns]

        frames = []
        try:
            # 1) Active Prescriptions
            lk_sql, lk_p = _like_clause("r.drug")
            rx_df = _q(f"""
                SELECT c.cohort_key, r.starttime AS event_time, r.stoptime AS event_end_time,
                       LOWER(TRIM(REGEXP_REPLACE(r.drug, '\\s+', ' ', 'g'))) AS raw_label,
                       COALESCE(r.route, '') AS route_literal_source,
                       COALESCE(r.drug_type, '') AS src_drug_type,
                       COALESCE(r.prod_strength, '') AS src_prod_desc,
                       r.dose_val_rx AS dose_val, r.dose_unit_rx AS dose_unit
                FROM mimiciv_hosp.prescriptions r
                JOIN pg_temp.{tmp_tbl} c ON r.hadm_id = c.hadm_id
                WHERE r.drug IS NOT NULL AND TRIM(r.drug) <> ''
                  AND r.starttime IS NOT NULL
                  AND (r.stoptime IS NULL OR r.stoptime >= r.starttime)
                  {rx_win}
                  {lk_sql};
            """, rx_w_params + lk_p)
            if not rx_df.empty:
                rx_df["source_clean_tok"] = rx_df["raw_label"].map(clean_formulary_token)
                rx_df = self._expand_token_matches(rx_df, qmap)
                if not rx_df.empty:
                    rx_df["channel"] = "rx_order"
                    rx_df["is_verified_admin"] = False
                    rx_df["is_rx_order"] = True
                    rx_df["has_linked_upstream_order"] = False
                    rx_df["route_evidence_source"] = np.where(rx_df["route_literal_source"].fillna("").astype(str).str.strip() != "", "rx_native", "none_observed")
                    rx_df["src_icu_ordercat"] = ""
                    rx_df["src_admin_type"] = ""
                    rx_df["dose_conflict_flag"] = False
                    frames.append(rx_df)

            # 2) Barcode eMAR: tuple-coherent dose/unit aggregation + per-event temporal POE/Pharm joins
            given_set = self.ont.mimic_given | self.ont.mimic_infusion_cont
            not_given_set = self.ont.mimic_not_given
            all_evt = sorted(given_set | not_given_set)
            lk_sql, lk_p = _like_clause("e.medication")
            em_df = _q(f"""
                WITH em_sub AS (
                    SELECT c.cohort_key, e.hadm_id, e.emar_id, e.emar_seq, e.poe_id, e.pharmacy_id,
                           e.charttime AS event_time, e.event_txt,
                           LOWER(TRIM(REGEXP_REPLACE(e.medication, '\\s+', ' ', 'g'))) AS raw_label
                    FROM mimiciv_hosp.emar e
                    JOIN pg_temp.{tmp_tbl} c ON e.hadm_id = c.hadm_id
                    WHERE e.medication IS NOT NULL AND TRIM(e.medication) <> ''
                      AND e.event_txt = ANY(%s)
                      {em_win}
                      {lk_sql}
                ),
                ed_agg AS (
                    SELECT ed.emar_id, ed.emar_seq,
                           CASE WHEN COUNT(DISTINCT NULLIF(BTRIM(ed.route), '')) = 1 THEN MIN(NULLIF(BTRIM(ed.route), ''))
                                WHEN COUNT(DISTINCT NULLIF(BTRIM(ed.route), '')) > 1 THEN 'ambiguous_detail_conflict'
                                ELSE NULL END AS ed_route,
                           COALESCE(STRING_AGG(DISTINCT NULLIF(BTRIM(ed.route), ''), ' | '), '') AS ed_all_routes,
                           COALESCE(STRING_AGG(DISTINCT NULLIF(BTRIM(ed.administration_type), ''), ' | '), '') AS admin_type,
                           STRING_AGG(DISTINCT COALESCE(ed.product_description, ''), ' | ') AS prod_desc,
                           -- Native Postgres composite tuple distinctness with whitespace trim
                           CASE WHEN COUNT(DISTINCT ROW(NULLIF(BTRIM(ed.dose_given), ''), NULLIF(BTRIM(ed.dose_given_unit), '')))
                                     FILTER (WHERE NULLIF(BTRIM(ed.dose_given), '') IS NOT NULL OR NULLIF(BTRIM(ed.dose_given_unit), '') IS NOT NULL) = 1
                                 AND BOOL_AND(NULLIF(BTRIM(ed.dose_given), '') IS NOT NULL AND NULLIF(BTRIM(ed.dose_given_unit), '') IS NOT NULL)
                                     FILTER (WHERE NULLIF(BTRIM(ed.dose_given), '') IS NOT NULL OR NULLIF(BTRIM(ed.dose_given_unit), '') IS NOT NULL)
                                THEN MIN(NULLIF(BTRIM(ed.dose_given), '')) ELSE NULL END AS dose_val,
                           CASE WHEN COUNT(DISTINCT ROW(NULLIF(BTRIM(ed.dose_given), ''), NULLIF(BTRIM(ed.dose_given_unit), '')))
                                     FILTER (WHERE NULLIF(BTRIM(ed.dose_given), '') IS NOT NULL OR NULLIF(BTRIM(ed.dose_given_unit), '') IS NOT NULL) = 1
                                 AND BOOL_AND(NULLIF(BTRIM(ed.dose_given), '') IS NOT NULL AND NULLIF(BTRIM(ed.dose_given_unit), '') IS NOT NULL)
                                     FILTER (WHERE NULLIF(BTRIM(ed.dose_given), '') IS NOT NULL OR NULLIF(BTRIM(ed.dose_given_unit), '') IS NOT NULL)
                                THEN MIN(NULLIF(BTRIM(ed.dose_given_unit), '')) ELSE NULL END AS dose_unit,
                           (
                               COUNT(DISTINCT ROW(NULLIF(BTRIM(ed.dose_given), ''), NULLIF(BTRIM(ed.dose_given_unit), '')))
                               FILTER (WHERE NULLIF(BTRIM(ed.dose_given), '') IS NOT NULL OR NULLIF(BTRIM(ed.dose_given_unit), '') IS NOT NULL) > 1
                           ) AS dose_conflict_flag
                    FROM mimiciv_hosp.emar_detail ed
                    WHERE EXISTS (SELECT 1 FROM em_sub s WHERE s.emar_id = ed.emar_id AND s.emar_seq = ed.emar_seq)
                    GROUP BY 1, 2
                ),
                poe_asof AS (
                    SELECT s.emar_id, s.emar_seq,
                           COUNT(p.poe_id) > 0 AS has_poe_asof,
                           CASE WHEN COUNT(DISTINCT NULLIF(BTRIM(pd.field_value), '')) = 1 THEN MIN(NULLIF(BTRIM(pd.field_value), ''))
                                WHEN COUNT(DISTINCT NULLIF(BTRIM(pd.field_value), '')) > 1 THEN 'ambiguous_detail_conflict'
                                ELSE NULL END AS poe_route,
                           COALESCE(STRING_AGG(DISTINCT NULLIF(BTRIM(pd.field_value), ''), ' | '), '') AS poe_all_routes
                    FROM em_sub s
                    JOIN mimiciv_hosp.poe p ON s.poe_id = p.poe_id AND s.hadm_id = p.hadm_id AND p.ordertime <= s.event_time
                    LEFT JOIN mimiciv_hosp.poe_detail pd ON pd.poe_id = p.poe_id AND pd.poe_seq = p.poe_seq AND pd.field_name = 'Route'
                    GROUP BY 1, 2
                ),
                ph_asof AS (
                    SELECT s.emar_id, s.emar_seq,
                           COUNT(ph.pharmacy_id) > 0 AS has_ph_asof,
                           CASE WHEN COUNT(DISTINCT NULLIF(BTRIM(ph.route), '')) = 1 THEN MIN(NULLIF(BTRIM(ph.route), ''))
                                WHEN COUNT(DISTINCT NULLIF(BTRIM(ph.route), '')) > 1 THEN 'ambiguous_detail_conflict'
                                ELSE NULL END AS ph_route,
                           COALESCE(STRING_AGG(DISTINCT NULLIF(BTRIM(ph.route), ''), ' | '), '') AS ph_all_routes
                    FROM em_sub s
                    JOIN mimiciv_hosp.pharmacy ph
                      ON s.pharmacy_id = ph.pharmacy_id AND s.hadm_id = ph.hadm_id
                     AND COALESCE(ph.entertime, ph.starttime) <= s.event_time
                     AND (ph.stoptime IS NULL OR ph.stoptime >= COALESCE(ph.starttime, ph.entertime))
                    GROUP BY 1, 2
                )
                SELECT s.cohort_key, s.event_time, s.event_time AS event_end_time,
                       s.event_txt, s.raw_label,
                       COALESCE(ea.ed_route, pr.poe_route, ph.ph_route, '') AS route_literal_source,
                       COALESCE(NULLIF(ea.ed_all_routes, ''), NULLIF(pr.poe_all_routes, ''), NULLIF(ph.ph_all_routes, ''), '') AS src_all_routes,
                       CASE
                           WHEN ea.ed_route IS NOT NULL THEN 'emar_detail_native'
                           WHEN pr.poe_route IS NOT NULL THEN 'poe_asof_inherited'
                           WHEN ph.ph_route IS NOT NULL THEN 'pharmacy_asof_inherited'
                           ELSE 'none_observed'
                       END AS route_evidence_source,
                       (COALESCE(pr.has_poe_asof, FALSE) OR COALESCE(ph.has_ph_asof, FALSE)) AS has_linked_upstream_order,
                       COALESCE(ea.admin_type, '') AS src_admin_type,
                       COALESCE(ea.prod_desc, '') AS src_prod_desc,
                       ea.dose_val, ea.dose_unit,
                       COALESCE(ea.dose_conflict_flag, FALSE) AS dose_conflict_flag
                FROM em_sub s
                LEFT JOIN ed_agg ea ON s.emar_id = ea.emar_id AND s.emar_seq = ea.emar_seq
                LEFT JOIN poe_asof pr ON s.emar_id = pr.emar_id AND s.emar_seq = pr.emar_seq
                LEFT JOIN ph_asof ph ON s.emar_id = ph.emar_id AND s.emar_seq = ph.emar_seq;
            """, [all_evt] + em_w_params + lk_p)
            if not em_df.empty:
                em_df["source_clean_tok"] = em_df["raw_label"].map(clean_formulary_token)
                em_df = self._expand_token_matches(em_df, qmap)
                if not em_df.empty:
                    is_giv = em_df["event_txt"].isin(given_set)
                    em_df["channel"] = np.where(is_giv, "emar_admin", "emar_not_given")
                    em_df["is_verified_admin"] = is_giv
                    em_df["is_rx_order"] = False
                    em_df["src_drug_type"] = ""
                    em_df["src_icu_ordercat"] = ""
                    frames.append(em_df)

            # 3) Independent Upstream Pharmacy Orders (aligned causally on COALESCE(entertime, starttime))
            if include_upstream_pharmacy:
                lk_sql, lk_p = _like_clause("ph.medication")
                ph_df = _q(f"""
                    SELECT c.cohort_key,
                           COALESCE(ph.entertime, ph.starttime) AS event_time,
                           ph.stoptime AS event_end_time,
                           LOWER(TRIM(REGEXP_REPLACE(ph.medication, '\\s+', ' ', 'g'))) AS raw_label,
                           COALESCE(ph.route, '') AS route_literal_source
                    FROM mimiciv_hosp.pharmacy ph
                    JOIN pg_temp.{tmp_tbl} c ON ph.hadm_id = c.hadm_id
                    WHERE ph.medication IS NOT NULL AND TRIM(ph.medication) <> ''
                      AND COALESCE(ph.entertime, ph.starttime) IS NOT NULL
                      AND (ph.stoptime IS NULL OR ph.stoptime >= COALESCE(ph.starttime, ph.entertime))
                      {ph_win}
                      {lk_sql};
                """, ph_w_params + lk_p)
                if not ph_df.empty:
                    ph_df["source_clean_tok"] = ph_df["raw_label"].map(clean_formulary_token)
                    ph_df = self._expand_token_matches(ph_df, qmap)
                    if not ph_df.empty:
                        ph_df["channel"] = "upstream_pharmacy_order"
                        ph_df["is_verified_admin"] = False
                        ph_df["is_rx_order"] = False
                        ph_df["has_linked_upstream_order"] = True
                        ph_df["route_evidence_source"] = np.where(ph_df["route_literal_source"].fillna("").astype(str).str.strip() != "", "pharmacy_native", "none_observed")
                        ph_df["src_drug_type"] = ""
                        ph_df["src_prod_desc"] = ""
                        ph_df["src_admin_type"] = ""
                        ph_df["src_icu_ordercat"] = ""
                        ph_df["dose_val"] = np.nan
                        ph_df["dose_unit"] = None
                        ph_df["dose_conflict_flag"] = False
                        frames.append(ph_df)

            # 4) ICU Inputevents (native stay_id_col join + consistent missing_icu_endtime policy)
            if include_icu_pump:
                lk_sql, lk_p = _like_clause("d.label")
                stay_join = "AND i.stay_id = c.stay_key" if stay_id_col is not None else ""
                icu_df = _q(f"""
                    SELECT c.cohort_key, i.starttime AS event_time, {icu_end_expr} AS event_end_time,
                           LOWER(TRIM(REGEXP_REPLACE(d.label, '\\s+', ' ', 'g'))) AS raw_label,
                           COALESCE(i.ordercategoryname, '') AS src_icu_ordercat,
                           i.amount AS dose_val, i.amountuom AS dose_unit
                    FROM mimiciv_icu.inputevents i
                    JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
                    JOIN pg_temp.{tmp_tbl} c ON i.hadm_id = c.hadm_id {stay_join}
                    WHERE COALESCE(i.amount, 0) > 0
                      AND COALESCE(i.statusdescription, '') <> 'Rewritten'
                      {icu_null_clause}
                      {icu_win}
                      {lk_sql};
                """, icu_w_params + lk_p)
                if not icu_df.empty:
                    icu_df["source_clean_tok"] = icu_df["raw_label"].map(clean_formulary_token)
                    icu_df = self._expand_token_matches(icu_df, qmap)
                    if not icu_df.empty:
                        icu_df["channel"] = "icu_pump"
                        icu_df["is_verified_admin"] = True
                        icu_df["is_rx_order"] = False
                        icu_df["has_linked_upstream_order"] = False
                        icu_df["route_literal_source"] = ""
                        icu_df["route_evidence_source"] = "icu_ordercategory"
                        icu_df["src_drug_type"] = ""
                        icu_df["src_prod_desc"] = ""
                        icu_df["src_admin_type"] = ""
                        icu_df["dose_conflict_flag"] = False
                        frames.append(icu_df)

            # 5) ED Pyxis (optional separately distributed MIMIC-IV-ED module — preflight to avoid UndefinedTable, C13!)
            if include_ed_pyxis:
                cur_ed = self.conn.cursor()
                try:
                    cur_ed.execute("SELECT to_regclass('mimiciv_ed.pyxis') IS NOT NULL AND to_regclass('mimiciv_ed.edstays') IS NOT NULL;")
                    has_ed_tables = bool(cur_ed.fetchone()[0])
                finally:
                    cur_ed.close()
                if not has_ed_tables:
                    warnings.warn(
                        "Optional MIMIC-IV-ED tables (mimiciv_ed.pyxis / mimiciv_ed.edstays) are not installed; "
                        "skipping ED Pyxis provenance extraction. Pass include_ed_pyxis=False (or --no-ed-pyxis) to silence.",
                        UserWarning,
                        stacklevel=2,
                    )
                else:
                    lk_sql, lk_p = _like_clause("p.name")
                    pyx_df = _q(f"""
                        SELECT c.cohort_key, p.charttime AS event_time, p.charttime AS event_end_time,
                               LOWER(TRIM(REGEXP_REPLACE(p.name, '\\s+', ' ', 'g'))) AS raw_label
                        FROM mimiciv_ed.pyxis p
                        JOIN mimiciv_ed.edstays e ON p.stay_id = e.stay_id
                        JOIN pg_temp.{tmp_tbl} c ON e.hadm_id = c.hadm_id
                        WHERE p.name IS NOT NULL AND TRIM(p.name) <> ''
                          {pyx_win}
                          {lk_sql};
                    """, pyx_w_params + lk_p)
                    if not pyx_df.empty:
                        pyx_df["source_clean_tok"] = pyx_df["raw_label"].map(clean_formulary_token)
                        pyx_df = self._expand_token_matches(pyx_df, qmap)
                        if not pyx_df.empty:
                            pyx_df["channel"] = "ed_pyxis"
                            pyx_df["is_verified_admin"] = False
                            pyx_df["is_rx_order"] = False
                            pyx_df["has_linked_upstream_order"] = False
                            pyx_df["route_literal_source"] = ""
                            pyx_df["route_evidence_source"] = "none_observed"
                            pyx_df["src_drug_type"] = ""
                            pyx_df["src_prod_desc"] = ""
                            pyx_df["src_admin_type"] = ""
                            pyx_df["src_icu_ordercat"] = ""
                            pyx_df["dose_val"] = np.nan
                            pyx_df["dose_unit"] = None
                            pyx_df["dose_conflict_flag"] = False
                            frames.append(pyx_df)

        except Exception:
            if self._owns_conn:
                try:
                    self.conn.rollback()
                except Exception:
                    pass
            raise
        finally:
            cur_d = self.conn.cursor()
            try:
                cur_d.execute(f"DROP TABLE IF EXISTS pg_temp.{tmp_tbl};")
                if self._owns_conn:
                    self.conn.commit()
            except Exception:
                pass
            finally:
                cur_d.close()

        return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    def _extract_nwicu_csv(
        self,
        coh: pd.DataFrame,
        qmap: dict[str, set[str]],
        all_target_toks: set[str],
        *,
        window: Optional[Tuple[float, float]],
        index_col: str,
        id_col: str,
        hadm_col: str,
        include_nwicu_confirmed: bool,
    ) -> pd.DataFrame:
        hosp_dir = self.data_dir / "nw_hosp"
        rx_path = hosp_dir / "prescriptions.csv.gz"
        em_path = hosp_dir / "emar.csv.gz"
        if not rx_path.exists() or not em_path.exists():
            raise FileNotFoundError(f"Expected NWICU files under {hosp_dir}")

        hadm_ids = set(coh[hadm_col].tolist())
        stems = _build_complete_prefilter_stems(all_target_toks)
        stem_pat = "|".join(re.escape(s) for s in stems) if stems is not None else None

        rx_chunks = []
        rx_link_chunks = []
        for ch in pd.read_csv(
            rx_path,
            usecols=["hadm_id", "pharmacy_id", "starttime", "stoptime", "drug", "route", "drug_type", "prod_strength", "dose_val_rx", "dose_unit_rx"],
            chunksize=500_000,
            low_memory=False,
        ):
            ch = ch[ch["hadm_id"].isin(hadm_ids) & ch["drug"].notna()]
            if ch.empty:
                continue
            # Keep unfiltered cohort linkage pool including drug & drug_type so L1 quarantine propagates
            lk = ch.loc[ch["pharmacy_id"].notna(), ["hadm_id", "pharmacy_id", "starttime", "stoptime", "drug", "route", "drug_type", "prod_strength"]]
            if not lk.empty:
                rx_link_chunks.append(lk)
            if stem_pat is not None:
                ch = ch[ch["drug"].astype(str).str.lower().str.contains(stem_pat, regex=True)]
            if not ch.empty:
                rx_chunks.append(ch)
        rx_all = pd.concat(rx_chunks, ignore_index=True) if rx_chunks else pd.DataFrame()
        rx_link_all = pd.concat(rx_link_chunks, ignore_index=True) if rx_link_chunks else pd.DataFrame()

        allowed_evt = ({"Applied", "Confirmed"} if include_nwicu_confirmed else {"Applied"}) | set(self.ont.nwicu_not_given)
        _nwicu_em_cols = {
            "hadm_id", "emar_id", "emar_seq", "charttime", "medication", "event_txt",
            "pharmacy_id", "route", "product_description", "administration_type",
            "dose_given", "dose_given_unit", "has_upstream_order",
        }
        em_chunks = []
        for ch in pd.read_csv(
            em_path,
            usecols=lambda c: c in _nwicu_em_cols,
            chunksize=500_000,
            low_memory=False,
        ):
            ch = ch[ch["hadm_id"].isin(hadm_ids) & ch["medication"].notna() & ch["event_txt"].isin(allowed_evt)]
            if ch.empty:
                continue
            if stem_pat is not None:
                ch = ch[ch["medication"].astype(str).str.lower().str.contains(stem_pat, regex=True)]
            if not ch.empty:
                em_chunks.append(ch)
        em_all = pd.concat(em_chunks, ignore_index=True) if em_chunks else pd.DataFrame()

        return self._extract_dataframes(
            coh, qmap, all_target_toks, window=window, index_col=index_col,
            id_col=id_col, hadm_col=hadm_col,
            include_icu_pump=False, include_ed_pyxis=False, include_upstream_pharmacy=False,
            include_nwicu_confirmed=include_nwicu_confirmed,
            override_frames={"prescriptions": rx_all, "prescriptions_link": rx_link_all, "emar": em_all},
            is_nwicu=True,
        )

    def _extract_dataframes(
        self,
        coh: pd.DataFrame,
        qmap: dict[str, set[str]],
        all_target_toks: set[str],
        *,
        window: Optional[Tuple[float, float]],
        index_col: str,
        id_col: str,
        hadm_col: str,
        stay_id_col: Optional[str] = None,
        include_icu_pump: bool,
        include_ed_pyxis: bool,
        include_upstream_pharmacy: bool,
        include_nwicu_confirmed: bool,
        missing_icu_endtime: str = "point",
        override_frames: Optional[dict] = None,
        is_nwicu: Optional[bool] = None,
    ) -> pd.DataFrame:
        src = override_frames if override_frames is not None else self.frames
        use_nw = is_nwicu if is_nwicu is not None else (self.db_type == "nwicu")
        clean_fn = clean_nwicu_drug_token if use_nw else clean_formulary_token

        # Internal collision-free cohort key `_rx2mar_cid` + optional `_rx2mar_stay`
        coh_link_dict = {
            "_rx2mar_cid": coh[id_col].to_numpy(),
            "_rx2mar_hadm": coh[hadm_col].to_numpy(),
        }
        if stay_id_col is not None:
            coh_link_dict["_rx2mar_stay"] = coh[stay_id_col].to_numpy()
        coh_link = pd.DataFrame(coh_link_dict)
        frames = []

        def _norm_join_id(s: pd.Series) -> pd.Series:
            if pd.api.types.is_object_dtype(s) or pd.api.types.is_string_dtype(s):
                cleaned = s.map(lambda v: np.nan if pd.isna(v) or str(v).strip() == "" else str(v).strip())
                return cleaned
            return s

        # Raw prescription candidate table carrying drug, drug_type, route, prod_strength & L1 role
        rx_src = src.get("prescriptions")
        rx_link_src = src.get("prescriptions_link") if src.get("prescriptions_link") is not None else rx_src
        rx_cand = None
        if rx_link_src is not None and not rx_link_src.empty and "pharmacy_id" in rx_link_src.columns:
            keep_c = ["hadm_id", "pharmacy_id", "starttime"] + [
                c for c in ["stoptime", "drug", "route", "drug_type", "prod_strength"] if c in rx_link_src.columns
            ]
            rc = rx_link_src[keep_c].copy()
            rc["pharmacy_id"] = _norm_join_id(rc["pharmacy_id"])
            rc = rc[rc["pharmacy_id"].notna()].copy()
            if not rc.empty:
                rc["_lk_rx_start"] = pd.to_datetime(rc["starttime"])
                if "stoptime" in rc.columns and not rc["stoptime"].isna().all():
                    rc_stop = pd.to_datetime(rc["stoptime"])
                    rc = rc[rc_stop.isna() | (rc_stop >= rc["_lk_rx_start"])].copy()
                if not rc.empty:
                    rc["_lk_drug"] = rc["drug"].fillna("").astype(str).str.strip() if "drug" in rc.columns else ""
                    rc["_lk_route"] = rc["route"].fillna("").astype(str).str.strip() if "route" in rc.columns else ""
                    rc["_lk_drug_type"] = rc["drug_type"].fillna("").astype(str).str.strip() if "drug_type" in rc.columns else ""
                    rc["_lk_prod"] = rc["prod_strength"].fillna("").astype(str).str.strip() if "prod_strength" in rc.columns else ""
                    rc["_lk_role"] = [
                        classify_clinical_role(
                            drug_name=d_v, route_str=r_v, product_desc=p_v, drug_type=dt_v
                        )
                        for d_v, r_v, p_v, dt_v in zip(
                            rc["_lk_drug"], rc["_lk_route"], rc["_lk_prod"], rc["_lk_drug_type"]
                        )
                    ]
                    rx_cand = rc[["hadm_id", "pharmacy_id", "_lk_rx_start", "_lk_route", "_lk_prod", "_lk_drug_type", "_lk_role"]].copy()

        # In-memory pharmacy fallback candidate table (uses COALESCE(entertime, starttime), excludes inverted)
        ph_src_all = src.get("pharmacy")
        ph_cand = None
        if ph_src_all is not None and not ph_src_all.empty and "pharmacy_id" in ph_src_all.columns and "route" in ph_src_all.columns:
            pkeep = ["hadm_id", "pharmacy_id"] + [c for c in ["entertime", "starttime", "stoptime", "route"] if c in ph_src_all.columns]
            pc = ph_src_all[pkeep].copy()
            pc["pharmacy_id"] = _norm_join_id(pc["pharmacy_id"])
            pc = pc[pc["pharmacy_id"].notna()].copy()
            if not pc.empty:
                et_c = pd.to_datetime(pc["entertime"]) if "entertime" in pc.columns else pd.Series(pd.NaT, index=pc.index)
                st_c = pd.to_datetime(pc["starttime"]) if "starttime" in pc.columns else pd.Series(pd.NaT, index=pc.index)
                pc["_lk_ph_time"] = et_c.fillna(st_c)
                if "stoptime" in pc.columns:
                    pc_stop = pd.to_datetime(pc["stoptime"])
                    pc_eff_st = st_c.fillna(et_c)
                    pc = pc[pc_stop.isna() | pc_eff_st.isna() | (pc_stop >= pc_eff_st)].copy()
                if not pc.empty:
                    pc["_lk_route"] = pc["route"].fillna("").astype(str).str.strip()
                    pc = pc[pc["_lk_route"] != ""].copy()
                    if not pc.empty:
                        ph_cand = pc[["hadm_id", "pharmacy_id", "_lk_ph_time", "_lk_route"]].copy()

        # 1) Prescriptions
        if rx_src is not None and not rx_src.empty:
            r = rx_src.merge(coh_link, left_on="hadm_id", right_on="_rx2mar_hadm", how="inner").copy()
            if not r.empty:
                r["event_time"] = pd.to_datetime(r["starttime"])
                if "stoptime" in r.columns and not r["stoptime"].isna().all():
                    r["event_end_time"] = pd.to_datetime(r["stoptime"])
                else:
                    r["event_end_time"] = pd.Series(pd.NaT, index=r.index, dtype=r["event_time"].dtype)
                r["raw_label"] = r["drug"].astype(str).str.strip().str.lower()
                r["source_clean_tok"] = r["drug"].map(clean_fn)
                r = self._expand_token_matches(r, qmap)
                if not r.empty:
                    r["channel"] = "rx_order"
                    r["is_verified_admin"] = False
                    r["is_rx_order"] = True
                    r["has_linked_upstream_order"] = False
                    r["route_literal_source"] = r["route"].fillna("").astype(str) if "route" in r.columns else ""
                    r["route_evidence_source"] = np.where(r["route_literal_source"].str.strip() != "", "rx_native", "none_observed")
                    r["src_drug_type"] = r["drug_type"].fillna("").astype(str) if "drug_type" in r.columns else ""
                    r["src_prod_desc"] = r["prod_strength"].fillna("").astype(str) if "prod_strength" in r.columns else ""
                    r["src_admin_type"] = ""
                    r["src_icu_ordercat"] = ""
                    r["dose_val"] = r["dose_val_rx"] if "dose_val_rx" in r.columns else np.nan
                    r["dose_unit"] = r["dose_unit_rx"] if "dose_unit_rx" in r.columns else None
                    r["dose_conflict_flag"] = False
                    r = r.drop(columns=[id_col], errors="ignore").rename(columns={"_rx2mar_cid": id_col})
                    frames.append(r[[
                        id_col, "drug", "source_clean_tok", "channel", "is_verified_admin", "is_rx_order",
                        "has_linked_upstream_order", "event_time", "event_end_time",
                        "route_literal_source", "route_evidence_source", "src_drug_type", "src_prod_desc",
                        "src_admin_type", "src_icu_ordercat", "raw_label", "dose_val", "dose_unit", "dose_conflict_flag",
                    ]])

        # 2) eMAR with PER-EVENT causal as-of (starttime <= charttime) linkage
        em_src = src.get("emar")
        if em_src is not None and not em_src.empty:
            e = em_src.merge(coh_link, left_on="hadm_id", right_on="_rx2mar_hadm", how="inner").copy()
            if not e.empty:
                e["event_time"] = pd.to_datetime(e["charttime"])
                e["event_end_time"] = e["event_time"]
                if use_nw:
                    giv_set = {"Applied", "Confirmed"} if include_nwicu_confirmed else {"Applied"}
                    ng_set = set(self.ont.nwicu_not_given)
                else:
                    giv_set = self.ont.mimic_given | self.ont.mimic_infusion_cont
                    ng_set = self.ont.mimic_not_given
                e = e[e["event_txt"].isin(giv_set | ng_set)].copy()
                e["raw_label"] = e["medication"].astype(str).str.strip().str.lower()
                e["source_clean_tok"] = e["medication"].map(clean_fn)
                e = self._expand_token_matches(e, qmap)
                if not e.empty:
                    # Permutation-invariant in-memory emar_detail grain dedup & header-conflict guard
                    dose_conflict_arr = np.zeros(len(e), dtype=bool)
                    all_routes_arr = np.full(len(e), "", dtype=object)
                    if "pharmacy_id" in e.columns:
                        e["pharmacy_id"] = _norm_join_id(e["pharmacy_id"])
                    if "emar_id" in e.columns and "emar_seq" in e.columns:
                        e["emar_id"] = _norm_join_id(e["emar_id"])
                        e["emar_seq"] = _norm_join_id(e["emar_seq"])
                        has_keys = e["emar_id"].notna() & e["emar_seq"].notna()
                        if has_keys.any() and e.loc[has_keys].duplicated(subset=["_rx2mar_cid", "drug", "emar_id", "emar_seq"]).any():
                            e_keyed = e.loc[has_keys].copy()
                            e_unkeyed = e.loc[~has_keys].copy()
                            # Deterministic canonical row sort for strict permutation invariance (incl. pharmacy_id & has_upstream_order)
                            sort_det_cols = [c for c in ["_rx2mar_cid", "drug", "emar_id", "emar_seq", "event_time", "event_txt", "pharmacy_id", "has_upstream_order", "administration_type", "route", "product_description", "dose_given", "dose_given_unit"] if c in e_keyed.columns]
                            e_keyed = e_keyed.sort_values(sort_det_cols, kind="mergesort", na_position="last")
                            from .episodes import _to_strict_bool
                            dedup_rows = []
                            for _, grp in e_keyed.groupby(["_rx2mar_cid", "drug", "emar_id", "emar_seq"], sort=True):
                                # Detect conflicting invariant header fields (event_time, given vs not_given, pharmacy_id, has_upstream_order)
                                uniq_times = grp["event_time"].dropna().unique()
                                has_g = bool(grp["event_txt"].isin(giv_set).any())
                                has_ng = bool(grp["event_txt"].isin(ng_set).any())
                                if len(uniq_times) > 1 or (has_g and has_ng):
                                    # Quarantine conflicting duplicate header rows rather than picking arbitrary iloc[0]
                                    continue
                                ph_conflict = False
                                sole_ph_val = None
                                has_sole_ph = False
                                if "pharmacy_id" in grp.columns:
                                    ph_nonnull = grp["pharmacy_id"].dropna()
                                    if not ph_nonnull.empty:
                                        norm_ph = set()
                                        nonblank_ph_vals = []
                                        for pv in ph_nonnull.tolist():
                                            if isinstance(pv, (int, np.integer)):
                                                norm_ph.add(str(int(pv)))
                                                nonblank_ph_vals.append(pv)
                                            elif isinstance(pv, (float, np.floating)) and np.isfinite(pv) and float(pv).is_integer():
                                                norm_ph.add(str(int(pv)))
                                                nonblank_ph_vals.append(pv)
                                            else:
                                                s_pv = str(pv).strip()
                                                if s_pv:
                                                    norm_ph.add(s_pv)
                                                    nonblank_ph_vals.append(s_pv if isinstance(pv, str) else pv)
                                        if len(norm_ph) > 1:
                                            ph_conflict = True
                                        elif len(norm_ph) == 1:
                                            sole_ph_val = nonblank_ph_vals[0]
                                            has_sole_ph = True
                                if ph_conflict:
                                    continue
                                up_conflict = False
                                sole_up_val = None
                                has_sole_up = False
                                if "has_upstream_order" in grp.columns:
                                    up_nonnull = grp["has_upstream_order"].dropna()
                                    if not up_nonnull.empty:
                                        up_arr = _to_strict_bool(up_nonnull, "has_upstream_order")
                                        if bool(up_arr.any()) and bool((~up_arr).any()):
                                            up_conflict = True
                                        else:
                                            sole_up_val = bool(up_arr[0])
                                            has_sole_up = True
                                if up_conflict:
                                    continue
                                base_r = grp.iloc[0].copy()
                                if has_sole_ph:
                                    base_r["pharmacy_id"] = sole_ph_val
                                if has_sole_up:
                                    base_r["has_upstream_order"] = sole_up_val
                                if "route" in grp.columns:
                                    rts_g = sorted({str(x).strip() for x in grp["route"].dropna() if str(x).strip()})
                                    base_r["_all_rt_g"] = " | ".join(rts_g)
                                    base_r["route"] = rts_g[0] if len(rts_g) == 1 else ("ambiguous_detail_conflict" if len(rts_g) > 1 else "")
                                else:
                                    base_r["_all_rt_g"] = ""
                                if "administration_type" in grp.columns:
                                    ats_g = sorted({str(x).strip() for x in grp["administration_type"].dropna() if str(x).strip()})
                                    base_r["administration_type"] = " | ".join(ats_g)
                                if "product_description" in grp.columns:
                                    ps_g = sorted({str(x).strip() for x in grp["product_description"].dropna() if str(x).strip()})
                                    base_r["product_description"] = " | ".join(ps_g)
                                dv_col = "dose_given" if "dose_given" in grp.columns else None
                                du_col = "dose_given_unit" if "dose_given_unit" in grp.columns else None
                                if dv_col or du_col:
                                    tuples_g = set()
                                    for _, gr in grp.iterrows():
                                        dv = str(gr[dv_col]).strip() if (dv_col and pd.notna(gr[dv_col])) else ""
                                        du = str(gr[du_col]).strip() if (du_col and pd.notna(gr[du_col])) else ""
                                        if dv or du:
                                            tuples_g.add((dv, du))
                                    if len(tuples_g) > 1:
                                        base_r["_dc_g"] = True
                                        if dv_col: base_r[dv_col] = np.nan
                                        if du_col: base_r[du_col] = None
                                    else:
                                        base_r["_dc_g"] = False
                                        if len(tuples_g) == 1:
                                            dv1, du1 = next(iter(tuples_g))
                                            if dv1 and du1:
                                                # Explicitly assign the sole complete tuple regardless of row ordering
                                                if dv_col: base_r[dv_col] = dv1
                                                if du_col: base_r[du_col] = du1
                                            else:
                                                if dv_col: base_r[dv_col] = np.nan
                                                if du_col: base_r[du_col] = None
                                        else:
                                            if dv_col: base_r[dv_col] = np.nan
                                            if du_col: base_r[du_col] = None
                                else:
                                    base_r["_dc_g"] = False
                                dedup_rows.append(base_r)
                            e_k_df = pd.DataFrame(dedup_rows) if dedup_rows else e_keyed.iloc[0:0].assign(_dc_g=pd.Series(dtype=bool), _all_rt_g=pd.Series(dtype=object))
                            if not e_unkeyed.empty:
                                e_unkeyed["_dc_g"] = False
                                e_unkeyed["_all_rt_g"] = ""
                                e = pd.concat([e_k_df, e_unkeyed], ignore_index=True)
                            else:
                                e = e_k_df.reset_index(drop=True)
                            dose_conflict_arr = e.pop("_dc_g").to_numpy(dtype=bool, copy=True) if len(e) else np.zeros(0, dtype=bool)
                            all_routes_arr = e.pop("_all_rt_g").to_numpy(dtype=object, copy=True) if len(e) else np.zeros(0, dtype=object)

                    if not e.empty:
                        e = e.reset_index(drop=True)
                        e["_em_rid"] = np.arange(len(e))
                        native_rt = e["route"].fillna("").astype(str).str.strip() if "route" in e.columns else pd.Series("", index=e.index)
                        native_ps = e["product_description"].fillna("").astype(str) if "product_description" in e.columns else pd.Series("", index=e.index)
                        # Writable NumPy copies for pandas 3.0 copy-on-write safety
                        if "has_upstream_order" in e.columns:
                            from .episodes import _to_strict_bool
                            has_up = _to_strict_bool(e["has_upstream_order"].fillna(False), "has_upstream_order")
                        else:
                            has_up = np.zeros(len(e), dtype=bool)
                        lit_rt = native_rt.to_numpy(dtype=object, copy=True)
                        ev_src = np.where(native_rt != "", "emar_native", "none_observed").astype(object)
                        prod_use = native_ps.to_numpy(dtype=object, copy=True)
                        dtype_use = np.full(len(e), "", dtype=object)
                        linked_q_role = np.full(len(e), "", dtype=object)
                        src_all_rt = all_routes_arr.copy()

                        if rx_cand is not None and "pharmacy_id" in e.columns:
                            # Filter candidate prescription links STRICTLY per eMAR row BEFORE aggregating route & role
                            e_ph = e.loc[e["pharmacy_id"].notna(), ["_em_rid", "hadm_id", "pharmacy_id", "event_time"]]
                            cand_m = e_ph.merge(
                                rx_cand, on=["hadm_id", "pharmacy_id"], how="inner"
                            )
                            if not cand_m.empty:
                                cand_m["_is_asof"] = cand_m["_lk_rx_start"].notna() & (cand_m["_lk_rx_start"] <= cand_m["event_time"])
                                cand_m["_is_fut"] = cand_m["_lk_rx_start"].notna() & (cand_m["_lk_rx_start"] > cand_m["event_time"])

                                asof_rows = cand_m[cand_m["_is_asof"]]
                                fut_rids = set(cand_m.loc[cand_m["_is_fut"], "_em_rid"].tolist())

                                asof_summary = {}
                                if not asof_rows.empty:
                                    for rid, grp in asof_rows.groupby("_em_rid", sort=False):
                                        rts = sorted({x for x in grp["_lk_route"] if x})
                                        prods = sorted({x for x in grp["_lk_prod"] if x})
                                        dtypes = sorted({x for x in grp["_lk_drug_type"] if x})
                                        roles = sorted({x for x in grp["_lk_role"] if x})
                                        non_ther_roles = [x for x in roles if x in _NON_THERAPEUTIC_ROLES]
                                        ther_roles = [x for x in roles if x == "therapeutic"]
                                        asof_summary[int(rid)] = (
                                            rts,
                                            prods[0] if len(prods) == 1 else "",
                                            dtypes[0] if len(dtypes) == 1 else "",
                                            non_ther_roles,
                                            bool(ther_roles),
                                        )

                                for idx_i, rid in enumerate(e["_em_rid"].to_numpy()):
                                    rid_i = int(rid)
                                    if rid_i in asof_summary:
                                        rts, prd, dtp, non_ther_roles, has_ther_role = asof_summary[rid_i]
                                        if non_ther_roles and not has_ther_role:
                                            # ALL linked as-of prescriptions are nontherapeutic (e.g., Peritoneal Dialysis/BASE/Supplies) -> propagate quarantine!
                                            linked_q_role[idx_i] = non_ther_roles[0]
                                            dtype_use[idx_i] = dtp
                                            ev_src[idx_i] = "linked_rx_quarantined"
                                            continue
                                        if non_ther_roles and has_ther_role:
                                            # Mixed therapeutic + nontherapeutic linkage -> flag explicitly, NEVER inherit route/State 3!
                                            lit_rt[idx_i] = "ambiguous_detail_conflict"
                                            src_all_rt[idx_i] = " | ".join(rts)
                                            ev_src[idx_i] = "linked_rx_mixed_role_conflict"
                                            continue
                                        has_up[idx_i] = True
                                        if dtype_use[idx_i] == "" and dtp:
                                            dtype_use[idx_i] = dtp
                                        if prod_use[idx_i] == "" and prd:
                                            prod_use[idx_i] = prd
                                        if lit_rt[idx_i] == "":
                                            if len(rts) == 1:
                                                lit_rt[idx_i] = rts[0]
                                                ev_src[idx_i] = "linked_rx_asof_inherited"
                                            elif len(rts) > 1:
                                                lit_rt[idx_i] = "ambiguous_detail_conflict"
                                                src_all_rt[idx_i] = " | ".join(rts)
                                                ev_src[idx_i] = "linked_rx_ambiguous"
                                    elif rid_i in fut_rids and lit_rt[idx_i] == "":
                                        ev_src[idx_i] = "linked_rx_future_blocked"

                        # In-memory pharmacy fallback when native & linked_rx routes are absent
                        if ph_cand is not None and "pharmacy_id" in e.columns:
                            e_ph_fb = e.loc[e["pharmacy_id"].notna(), ["_em_rid", "hadm_id", "pharmacy_id", "event_time"]]
                            pm = e_ph_fb.merge(
                                ph_cand, on=["hadm_id", "pharmacy_id"], how="inner"
                            )
                            if not pm.empty:
                                pm_ok = pm[pm["_lk_ph_time"].notna() & (pm["_lk_ph_time"] <= pm["event_time"])]
                                if not pm_ok.empty:
                                    ph_sum = {int(rid): sorted({x for x in grp["_lk_route"] if x}) for rid, grp in pm_ok.groupby("_em_rid", sort=False)}
                                    for idx_i, rid in enumerate(e["_em_rid"].to_numpy()):
                                        rid_i = int(rid)
                                        if rid_i in ph_sum:
                                            has_up[idx_i] = True
                                            if lit_rt[idx_i] == "":
                                                rts = ph_sum[rid_i]
                                                if len(rts) == 1:
                                                    lit_rt[idx_i] = rts[0]
                                                    ev_src[idx_i] = "pharmacy_asof_inherited"
                                                elif len(rts) > 1:
                                                    lit_rt[idx_i] = "ambiguous_detail_conflict"
                                                    src_all_rt[idx_i] = " | ".join(rts)
                                                    ev_src[idx_i] = "pharmacy_ambiguous"

                        is_giv = e["event_txt"].isin(giv_set)
                        e["channel"] = np.where(is_giv, "emar_admin", "emar_not_given")
                        e["is_verified_admin"] = is_giv
                        e["is_rx_order"] = False
                        e["has_linked_upstream_order"] = has_up
                        e["route_literal_source"] = lit_rt
                        e["src_all_routes"] = src_all_rt
                        e["route_evidence_source"] = ev_src
                        e["src_drug_type"] = dtype_use
                        e["src_linked_quarantine_role"] = linked_q_role
                        e["src_prod_desc"] = prod_use
                        e["src_admin_type"] = e["administration_type"].fillna("").astype(str) if "administration_type" in e.columns else ""
                        e["src_icu_ordercat"] = ""
                        e["dose_val"] = e["dose_given"] if "dose_given" in e.columns else np.nan
                        e["dose_unit"] = e["dose_given_unit"] if "dose_given_unit" in e.columns else None
                        e["dose_conflict_flag"] = dose_conflict_arr
                        e = e.drop(columns=[id_col], errors="ignore").rename(columns={"_rx2mar_cid": id_col})
                        frames.append(e[[
                            id_col, "drug", "source_clean_tok", "channel", "is_verified_admin", "is_rx_order",
                            "has_linked_upstream_order", "event_time", "event_end_time",
                            "route_literal_source", "src_all_routes", "route_evidence_source", "src_drug_type", "src_linked_quarantine_role", "src_prod_desc",
                            "src_admin_type", "src_icu_ordercat", "raw_label", "dose_val", "dose_unit", "dose_conflict_flag",
                        ]])

        # 3) In-memory upstream pharmacy table aligned causally on COALESCE(entertime, starttime), excluding inverted intervals
        ph_src = src.get("pharmacy")
        if include_upstream_pharmacy and ph_src is not None and not ph_src.empty:
            p = ph_src.merge(coh_link, left_on="hadm_id", right_on="_rx2mar_hadm", how="inner").copy()
            if not p.empty:
                st_s = pd.to_datetime(p["starttime"]) if ("starttime" in p.columns and not p["starttime"].isna().all()) else None
                et_s = pd.to_datetime(p["entertime"]) if ("entertime" in p.columns and not p["entertime"].isna().all()) else None
                sp_s = pd.to_datetime(p["stoptime"]) if ("stoptime" in p.columns and not p["stoptime"].isna().all()) else None
                # Exclude inverted pharmacy orders (`stoptime < COALESCE(starttime, entertime)`) BEFORE setting causal event_time
                eff_st = st_s.fillna(et_s) if (st_s is not None and et_s is not None) else (st_s if st_s is not None else et_s)
                if sp_s is not None and eff_st is not None:
                    inv_ph = sp_s.notna() & eff_st.notna() & (sp_s < eff_st)
                    if inv_ph.any():
                        p = p.loc[~inv_ph].copy()
                        if st_s is not None: st_s = st_s.loc[p.index]
                        if et_s is not None: et_s = et_s.loc[p.index]
                        sp_s = sp_s.loc[p.index]
            if not p.empty:
                if et_s is not None and st_s is not None:
                    p["event_time"] = et_s.fillna(st_s)
                elif et_s is not None:
                    p["event_time"] = et_s
                elif st_s is not None:
                    p["event_time"] = st_s
                else:
                    p["event_time"] = pd.Series(pd.NaT, index=p.index, dtype=coh[index_col].dtype)
                if sp_s is not None:
                    p["event_end_time"] = sp_s
                else:
                    p["event_end_time"] = pd.Series(pd.NaT, index=p.index, dtype=p["event_time"].dtype)
                med_col = "medication" if "medication" in p.columns else "drug"
                p["raw_label"] = p[med_col].astype(str).str.strip().str.lower()
                p["source_clean_tok"] = p[med_col].map(clean_fn)
                p = self._expand_token_matches(p, qmap)
                if not p.empty:
                    p["channel"] = "upstream_pharmacy_order"
                    p["is_verified_admin"] = False
                    p["is_rx_order"] = False
                    p["has_linked_upstream_order"] = True
                    p["route_literal_source"] = p["route"].fillna("").astype(str) if "route" in p.columns else ""
                    p["route_evidence_source"] = np.where(p["route_literal_source"].str.strip() != "", "pharmacy_native", "none_observed")
                    p["src_drug_type"] = ""
                    p["src_prod_desc"] = ""
                    p["src_admin_type"] = ""
                    p["src_icu_ordercat"] = ""
                    p["dose_val"] = np.nan
                    p["dose_unit"] = None
                    p["dose_conflict_flag"] = False
                    p = p.drop(columns=[id_col], errors="ignore").rename(columns={"_rx2mar_cid": id_col})
                    frames.append(p[[
                        id_col, "drug", "source_clean_tok", "channel", "is_verified_admin", "is_rx_order",
                        "has_linked_upstream_order", "event_time", "event_end_time",
                        "route_literal_source", "route_evidence_source", "src_drug_type", "src_prod_desc",
                        "src_admin_type", "src_icu_ordercat", "raw_label", "dose_val", "dose_unit", "dose_conflict_flag",
                    ]])

        # 4) ICU inputevents with explicit stay_id_col join & backend-consistent missing_icu_endtime policy
        icu_src = src.get("inputevents")
        if include_icu_pump and icu_src is not None and not icu_src.empty:
            for req in ["hadm_id", "starttime", "amount"]:
                if req not in icu_src.columns:
                    raise ValueError(f"In-memory inputevents DataFrame must contain '{req}'")
            if stay_id_col is not None:
                if "stay_id" not in icu_src.columns:
                    raise ValueError(
                        "In-memory inputevents DataFrame must contain 'stay_id' when stay_id_col is specified"
                    )
                ic = icu_src.merge(coh_link, left_on=["hadm_id", "stay_id"], right_on=["_rx2mar_hadm", "_rx2mar_stay"], how="inner").copy()
            else:
                ic = icu_src.merge(coh_link, left_on="hadm_id", right_on="_rx2mar_hadm", how="inner").copy()
            if not ic.empty:
                ic = ic[pd.to_numeric(ic["amount"], errors="coerce").fillna(0) > 0]
                if "statusdescription" in ic.columns:
                    ic = ic[ic["statusdescription"].fillna("").astype(str) != "Rewritten"]
                ic["event_time"] = pd.to_datetime(ic["starttime"])
                if "endtime" in ic.columns and not ic["endtime"].isna().all():
                    ic_end = pd.to_datetime(ic["endtime"])
                else:
                    ic_end = pd.Series(pd.NaT, index=ic.index, dtype=ic["event_time"].dtype)
                if missing_icu_endtime == "point":
                    ic["event_end_time"] = ic_end.fillna(ic["event_time"])
                elif missing_icu_endtime == "exclude":
                    ic = ic[ic_end.notna()].copy()
                    ic["event_end_time"] = ic_end.loc[ic.index]
                else:
                    ic["event_end_time"] = ic_end
                lbl_col = "label" if "label" in ic.columns else "drug"
                ic["raw_label"] = ic[lbl_col].astype(str).str.strip().str.lower()
                ic["source_clean_tok"] = ic[lbl_col].map(clean_fn)
                ic = self._expand_token_matches(ic, qmap)
                if not ic.empty:
                    ic["channel"] = "icu_pump"
                    ic["is_verified_admin"] = True
                    ic["is_rx_order"] = False
                    ic["has_linked_upstream_order"] = False
                    ic["route_literal_source"] = ""
                    ic["route_evidence_source"] = "icu_ordercategory"
                    ic["src_drug_type"] = ""
                    ic["src_prod_desc"] = ""
                    ic["src_admin_type"] = ""
                    ic["src_icu_ordercat"] = ic["ordercategoryname"].fillna("").astype(str) if "ordercategoryname" in ic.columns else ""
                    ic["dose_val"] = ic["amount"]
                    ic["dose_unit"] = ic["amountuom"] if "amountuom" in ic.columns else None
                    ic["dose_conflict_flag"] = False
                    ic = ic.drop(columns=[id_col], errors="ignore").rename(columns={"_rx2mar_cid": id_col})
                    frames.append(ic[[
                        id_col, "drug", "source_clean_tok", "channel", "is_verified_admin", "is_rx_order",
                        "has_linked_upstream_order", "event_time", "event_end_time",
                        "route_literal_source", "route_evidence_source", "src_drug_type", "src_prod_desc",
                        "src_admin_type", "src_icu_ordercat", "raw_label", "dose_val", "dose_unit", "dose_conflict_flag",
                    ]])

        # 5) In-memory ED Pyxis
        pyx_src = src.get("ed_pyxis")
        if include_ed_pyxis and pyx_src is not None and not pyx_src.empty:
            px = pyx_src.merge(coh_link, left_on="hadm_id", right_on="_rx2mar_hadm", how="inner").copy()
            if not px.empty:
                px["event_time"] = pd.to_datetime(px["charttime"])
                px["event_end_time"] = px["event_time"]
                nm_col = "name" if "name" in px.columns else "drug"
                px["raw_label"] = px[nm_col].astype(str).str.strip().str.lower()
                px["source_clean_tok"] = px[nm_col].map(clean_fn)
                px = self._expand_token_matches(px, qmap)
                if not px.empty:
                    px["channel"] = "ed_pyxis"
                    px["is_verified_admin"] = False
                    px["is_rx_order"] = False
                    px["has_linked_upstream_order"] = False
                    px["route_literal_source"] = ""
                    px["route_evidence_source"] = "none_observed"
                    px["src_drug_type"] = ""
                    px["src_prod_desc"] = ""
                    px["src_admin_type"] = ""
                    px["src_icu_ordercat"] = ""
                    px["dose_val"] = np.nan
                    px["dose_unit"] = None
                    px["dose_conflict_flag"] = False
                    px = px.drop(columns=[id_col], errors="ignore").rename(columns={"_rx2mar_cid": id_col})
                    frames.append(px[[
                        id_col, "drug", "source_clean_tok", "channel", "is_verified_admin", "is_rx_order",
                        "has_linked_upstream_order", "event_time", "event_end_time",
                        "route_literal_source", "route_evidence_source", "src_drug_type", "src_prod_desc",
                        "src_admin_type", "src_icu_ordercat", "raw_label", "dose_val", "dose_unit", "dose_conflict_flag",
                    ]])

        return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def connect_mimic4(
    dsn_or_conn=None,
    *,
    host: str = "localhost",
    port: int = 5432,
    dbname: str = "mimiciv",
    user: str = "postgres",
    password: Optional[str] = None,
) -> Rx2MarEngine:
    import psycopg2

    if dsn_or_conn is not None and not isinstance(dsn_or_conn, str):
        return Rx2MarEngine(backend="mimic4_postgres", conn=dsn_or_conn, owns_conn=False, db_type="mimic4")
    if isinstance(dsn_or_conn, str):
        conn = psycopg2.connect(dsn_or_conn)
    else:
        kw = {"host": host, "port": port, "dbname": dbname, "user": user}
        if password is not None:
            kw["password"] = password
        conn = psycopg2.connect(**kw)
    return Rx2MarEngine(backend="mimic4_postgres", conn=conn, owns_conn=True, db_type="mimic4")


def connect_nwicu(data_dir: Union[str, Path]) -> Rx2MarEngine:
    return Rx2MarEngine(backend="nwicu_csv", data_dir=Path(data_dir), db_type="nwicu")


# ==============================================================================
# STEP 2: Cohort-Level Exposure Reconciliation Table
# ==============================================================================

def _build_reconciled_empty(grid: pd.DataFrame, id_col: str, detailed: bool) -> pd.DataFrame:
    out = grid.copy()
    out["rx_exposed"] = 0
    out["admin_exposed"] = 0
    out["reconciliation_state"] = "Unexposed"
    out["first_rx_start_hr"] = np.nan
    out["first_within_window_rx_hr"] = np.nan
    out["carried_in_rx_order"] = False
    out["first_verified_evidence_hr"] = np.nan
    out["evidence_minus_rx_window_hr"] = np.nan
    out["n_admin_source_records"] = 0
    out["has_same_timestamp_cross_channel"] = False
    out["primary_route"] = None
    out["primary_route_raw"] = None
    out["first_admin_route"] = None
    out["first_rx_route"] = None
    out["observed_route_set"] = ""
    out["mixed_route"] = False
    out["any_unresolved_route"] = False
    if detailed:
        out["five_state_provenance"] = 0
        out["has_upstream_order"] = 0
        out["has_emar_admin"] = 0
        out["has_icu_pump"] = 0
        out["has_ed_pyxis"] = 0
        out["has_explicit_not_given"] = 0
        out["route_track_used"] = None
    return out.sort_values([id_col, "drug"]).reset_index(drop=True)


def reconcile_cohort(
    cohort_df: pd.DataFrame,
    events_df: pd.DataFrame,
    *,
    drugs: Optional[Union[str, Sequence[str]]] = None,
    id_col: str = "hadm_id",
    detailed: bool = False,
) -> pd.DataFrame:
    if id_col not in cohort_df.columns:
        raise ValueError(f"cohort_df missing id_col='{id_col}'")
    if cohort_df[id_col].isna().any():
        raise ValueError(f"cohort_df contains null identifiers in id_col='{id_col}'")
    if cohort_df[id_col].duplicated().any():
        raise ValueError(f"cohort_df has duplicate identifiers in id_col='{id_col}'")

    ids = cohort_df[id_col].tolist()
    if drugs is not None:
        drug_keys = list(_normalize_drug_query(drugs, allow_overlapping_queries=True).keys())
    elif not events_df.empty:
        drug_keys = sorted(events_df["drug"].dropna().unique().tolist())
    else:
        raise ValueError("Provide `drugs` explicitly when `events_df` is empty.")

    grid = pd.MultiIndex.from_product([ids, drug_keys], names=[id_col, "drug"]).to_frame(index=False)
    if events_df.empty:
        return _build_reconciled_empty(grid, id_col, detailed)

    from .episodes import _to_strict_bool
    ev = events_df.sort_values([id_col, "drug", "event_time", "channel", "route_resolved"], kind="mergesort").copy()
    ev["_is_rx_b"] = _to_strict_bool(ev["is_rx_order"], "is_rx_order")
    ev["_is_ad_b"] = _to_strict_bool(ev["is_verified_admin"], "is_verified_admin")
    ev["_has_lu_b"] = _to_strict_bool(ev["has_linked_upstream_order"].fillna(False), "has_linked_upstream_order")

    rx_ev = ev[ev["_is_rx_b"]]
    rx_agg = rx_ev.groupby([id_col, "drug"], as_index=False).agg(
        rx_exposed=("_is_rx_b", lambda s: 1),
        first_rx_start_hr=("rel_hr", "min"),
        first_within_window_rx_hr=("within_window_start_hr", "min"),
        carried_in_rx_order=("carried_in_before_window", "any"),
        first_rx_route=("route_resolved", "first"),
        _rx_route_raw=("route_raw", "first"),
        _rx_track=("route_track_used", "first"),
    )

    ad_ev = ev[ev["_is_ad_b"]].copy()
    ad_agg = ad_ev.groupby([id_col, "drug"], as_index=False).agg(
        admin_exposed=("_is_ad_b", lambda s: 1),
        first_verified_evidence_hr=("within_window_start_hr", "min"),
        _first_admin_time=("event_time", "min"),
        n_admin_source_records=("_is_ad_b", "size"),
        first_admin_route=("route_resolved", "first"),
        _ad_route_raw=("route_raw", "first"),
        _ad_track=("route_track_used", "first"),
        has_emar_admin=("channel", lambda s: int((s == "emar_admin").any())),
        has_icu_pump=("channel", lambda s: int((s == "icu_pump").any())),
    )
    # Linked upstream order strictly at first administration time (prevents later-admin retroactive State 3)
    if not ad_ev.empty:
        ad_with_first = ad_ev.merge(ad_agg[[id_col, "drug", "_first_admin_time"]], on=[id_col, "drug"], how="left")
        first_ad_lu = (
            ad_with_first[ad_with_first["event_time"] == ad_with_first["_first_admin_time"]]
            .groupby([id_col, "drug"], as_index=False)["_has_lu_b"]
            .any()
            .rename(columns={"_has_lu_b": "_has_linked_up"})
        )
        first_ad_lu["_has_linked_up"] = first_ad_lu["_has_linked_up"].astype(int)
        ad_agg = ad_agg.merge(first_ad_lu, on=[id_col, "drug"], how="left")
    else:
        ad_agg["_has_linked_up"] = pd.Series(dtype=int)

    if not ad_ev.empty:
        cc = ad_ev.groupby([id_col, "drug", "event_time"])["channel"].nunique().reset_index(name="_nch")
        cc_flag = cc[cc["_nch"] > 1].groupby([id_col, "drug"], as_index=False).size()
        cc_flag["has_same_timestamp_cross_channel"] = True
    else:
        cc_flag = pd.DataFrame(columns=[id_col, "drug", "has_same_timestamp_cross_channel"])

    exp_ev = ev[ev["_is_rx_b"] | ev["_is_ad_b"]]
    rt_agg = exp_ev.groupby([id_col, "drug"], as_index=False).agg(
        observed_route_set=("route_resolved", lambda s: "|".join(sorted({str(x) for x in s.dropna() if str(x)}))),
        _n_distinct_resolved=("route_resolved", lambda s: len({str(x) for x in s.dropna() if str(x) and str(x) not in _UNRESOLVED_ROUTES})),
        any_unresolved_route=("route_resolved", lambda s: bool(s.isna().any() or s.isin(_UNRESOLVED_ROUTES).any())),
    )
    rt_agg["mixed_route"] = rt_agg["_n_distinct_resolved"] > 1

    # Temporally safe upstream order provenance:
    #   - If Admin=1: require linked preceding POE/Pharm (`_has_linked_up == 1`) OR independent pharmacy order with `event_time <= first_admin_time`!
    #   - If Admin=0: any independent pharmacy order within window qualifies for State 52!
    ph_ev = ev[ev["channel"] == "upstream_pharmacy_order"]
    ph_agg = ph_ev.groupby([id_col, "drug"], as_index=False).agg(
        _first_ph_time=("event_time", "min"),
        _has_any_ph=("channel", lambda s: 1),
    )

    ng_agg = ev[ev["channel"] == "emar_not_given"].groupby([id_col, "drug"], as_index=False).size().rename(columns={"size": "_n_ng"})
    ng_agg["has_explicit_not_given"] = 1
    pyx_agg = ev[ev["channel"] == "ed_pyxis"].groupby([id_col, "drug"], as_index=False).size().rename(columns={"size": "_n_pyx"})
    pyx_agg["has_ed_pyxis"] = 1

    out = grid.merge(rx_agg, on=[id_col, "drug"], how="left")
    out = out.merge(ad_agg, on=[id_col, "drug"], how="left")
    out = out.merge(cc_flag[[id_col, "drug", "has_same_timestamp_cross_channel"]], on=[id_col, "drug"], how="left")
    out = out.merge(rt_agg[[id_col, "drug", "observed_route_set", "mixed_route", "any_unresolved_route"]], on=[id_col, "drug"], how="left")
    out = out.merge(ph_agg, on=[id_col, "drug"], how="left")
    out = out.merge(ng_agg[[id_col, "drug", "has_explicit_not_given"]], on=[id_col, "drug"], how="left")
    out = out.merge(pyx_agg[[id_col, "drug", "has_ed_pyxis"]], on=[id_col, "drug"], how="left")

    for c in ["rx_exposed", "admin_exposed", "n_admin_source_records", "has_emar_admin", "has_icu_pump", "has_explicit_not_given", "has_ed_pyxis", "_has_linked_up", "_has_any_ph"]:
        out[c] = out[c].fillna(0).astype(int)
    for bc in ["carried_in_rx_order", "has_same_timestamp_cross_channel", "mixed_route", "any_unresolved_route"]:
        out[bc] = out[bc].fillna(False).astype(bool)
    out["observed_route_set"] = out["observed_route_set"].fillna("")

    # Enforce strict temporal precedence for State 3 (no post-admin pharmacy leakage!)
    ph_precedes_admin = out["_first_ph_time"].notna() & out["_first_admin_time"].notna() & (out["_first_ph_time"] <= out["_first_admin_time"])
    out["has_upstream_order"] = np.where(
        out["admin_exposed"] == 1,
        ((out["_has_linked_up"] == 1) | ph_precedes_admin).astype(int),
        (out["_has_any_ph"] == 1).astype(int),
    )

    out["evidence_minus_rx_window_hr"] = out["first_verified_evidence_hr"] - out["first_within_window_rx_hr"]
    out["primary_route"] = out["first_admin_route"].fillna(out["first_rx_route"])
    out["primary_route_raw"] = out["_ad_route_raw"].fillna(out["_rx_route_raw"])
    out["route_track_used"] = out["_ad_track"].fillna(out["_rx_track"])

    out["reconciliation_state"] = np.select(
        [
            (out["rx_exposed"] == 1) & (out["admin_exposed"] == 1),
            (out["rx_exposed"] == 1) & (out["admin_exposed"] == 0),
            (out["rx_exposed"] == 0) & (out["admin_exposed"] == 1),
        ],
        ["Concordant", "Order_No_Observed_Admin", "Admin_No_Matched_Rx"],
        default="Unexposed",
    )

    base_cols = [
        id_col, "drug", "rx_exposed", "admin_exposed", "reconciliation_state",
        "first_rx_start_hr", "first_within_window_rx_hr", "carried_in_rx_order",
        "first_verified_evidence_hr", "evidence_minus_rx_window_hr",
        "n_admin_source_records", "has_same_timestamp_cross_channel",
        "primary_route", "primary_route_raw", "first_admin_route", "first_rx_route",
        "observed_route_set", "mixed_route", "any_unresolved_route",
    ]
    if detailed:
        out["five_state_provenance"] = classify_five_states(
            out["rx_exposed"],
            out["admin_exposed"],
            out["has_upstream_order"],
            out["has_explicit_not_given"],
            out["has_ed_pyxis"],
        )
        base_cols += [
            "five_state_provenance", "has_upstream_order", "has_emar_admin", "has_icu_pump",
            "has_ed_pyxis", "has_explicit_not_given", "route_track_used",
        ]

    return out[base_cols].sort_values([id_col, "drug"]).reset_index(drop=True)


# ==============================================================================
# STEP 3: Automated Ascertainment & Exploratory Residual Diagnostic Card
# ==============================================================================

def _cohen_kappa_and_po(a: np.ndarray, b: np.ndarray) -> Tuple[float, float]:
    n = len(a)
    if n == 0:
        return float("nan"), float("nan")
    po = float(np.mean(a == b))
    pe = float(np.mean(a == 1) * np.mean(b == 1) + np.mean(a == 0) * np.mean(b == 0))
    if abs(1.0 - pe) < 1e-12:
        return float("nan"), po
    return (po - pe) / (1.0 - pe), po


def _evaluate_mimic_calendar_era(
    cohort_df: pd.DataFrame,
    *,
    in_high_emar_era_col: Optional[str],
    adm_yr_lo_col: Optional[str],
    adm_yr_hi_col: Optional[str],
    anchor_year_group_col: Optional[str],
    anchor_year_col: Optional[str],
    admittime_col: Optional[str],
    high_emar_min_year: int,
) -> str:
    n_tot = len(cohort_df)
    if n_tot == 0:
        return "UNKNOWN (empty cohort)"

    # Strictly validate precomputed binary domain: ONLY exact {0, 1, True, False}; any string/other is invalid!
    if in_high_emar_era_col is not None:
        if in_high_emar_era_col not in cohort_df.columns:
            raise KeyError(f"in_high_emar_era_col='{in_high_emar_era_col}' not found in cohort_df")
        s = cohort_df[in_high_emar_era_col]
        n_hi, n_low, n_inv = 0, 0, 0
        for v in s:
            if pd.isna(v):
                n_inv += 1
            elif isinstance(v, (bool, np.bool_)):
                if bool(v): n_hi += 1
                else: n_low += 1
            elif isinstance(v, (int, np.integer, float, np.floating)) and not isinstance(v, bool) and v in (0, 1):
                if int(v) == 1: n_hi += 1
                else: n_low += 1
            else:
                n_inv += 1
        if n_hi == n_tot and n_low == 0 and n_inv == 0:
            return f"OK: all {n_hi}/{n_tot} stays confirmed high-eMAR"
        return f"WARNING: {n_low} non-high-eMAR, {n_inv} invalid/unknown, {n_hi} confirmed high-eMAR (N={n_tot})"

    yr_lo = None
    yr_hi = None
    if adm_yr_lo_col is not None:
        if adm_yr_lo_col not in cohort_df.columns:
            raise KeyError(f"adm_yr_lo_col='{adm_yr_lo_col}' not found in cohort_df")
        yr_lo = pd.to_numeric(cohort_df[adm_yr_lo_col], errors="coerce")
        yr_hi = pd.to_numeric(cohort_df[adm_yr_hi_col], errors="coerce") if (adm_yr_hi_col and adm_yr_hi_col in cohort_df.columns) else yr_lo
    elif anchor_year_group_col is not None:
        for c in [anchor_year_group_col, anchor_year_col, admittime_col]:
            if c is None or c not in cohort_df.columns:
                raise KeyError(
                    "Native MIMIC-IV era derivation requires anchor_year_group_col, anchor_year_col, and admittime_col "
                    f"(missing: '{c}')."
                )
        grp = cohort_df[anchor_year_group_col].astype(str).str.extract(r"^\s*(\d{4})\s*-\s*(\d{4})\s*$")
        g_lo = pd.to_numeric(grp[0], errors="coerce")
        g_hi = pd.to_numeric(grp[1], errors="coerce")
        anch = pd.to_numeric(cohort_df[anchor_year_col], errors="coerce")
        adm_y = pd.to_datetime(cohort_df[admittime_col], errors="coerce").dt.year
        offset = adm_y - anch
        yr_lo = g_lo + offset
        yr_hi = g_hi + offset
    elif anchor_year_col is not None:
        raise ValueError(
            "Do not pass native MIMIC-IV `anchor_year_col` alone because MIMIC-IV `anchor_year` is a shifted year! "
            "Pass `anchor_year_group_col` + `anchor_year_col` + `admittime_col`, OR precomputed `adm_yr_lo_col` / `in_high_emar_era_col`."
        )
    else:
        return "Not_Checked"

    unk = yr_lo.isna() | yr_hi.isna() | (~np.isfinite(yr_lo)) | (~np.isfinite(yr_hi)) | (yr_lo > yr_hi)
    conf_hi = (~unk) & (yr_lo >= high_emar_min_year)
    conf_early = (~unk) & (yr_hi < high_emar_min_year)
    trans = (~unk) & (yr_lo < high_emar_min_year) & (yr_hi >= high_emar_min_year)
    n_hi, n_er, n_tr, n_uk = int(conf_hi.sum()), int(conf_early.sum()), int(trans.sum()), int(unk.sum())
    if n_hi == n_tot and n_er == 0 and n_tr == 0 and n_uk == 0:
        return f"OK: all {n_hi}/{n_tot} stays confirmed calendar year >={high_emar_min_year}"
    return (
        f"WARNING: {n_er} confirmed pre-{high_emar_min_year}, {n_tr} transition-era, "
        f"{n_uk} unknown, {n_hi} confirmed >={high_emar_min_year} (N={n_tot})"
    )


def run_clustered_residual_diagnostic(
    y: np.ndarray,
    rx_s: np.ndarray,
    ad_s: np.ndarray,
    X_s: np.ndarray,
    cl_g: np.ndarray,
    *,
    min_comparator: int = 20,
    min_discordant: int = 10,
) -> dict:
    """
    Shared exploratory patient-clustered augmented residual diagnostic used by BOTH `audit_exposure`
    AND `scripts/v2_41_mechanism_predictors_and_propagation.py` (guarantees 100% engine/script parity!).

    Enforces:
      - Strictly binary comparator/discordant outcome support (>=2 events AND >=2 non-events per fitted cell)
      - Exact linear-algebra row-space contrast estimability (`rank(vstack([X, R])) == rank(X)`)
      - Positive-definite contrast covariance (`min eigenvalue > 1e-12`, strictly positive diagonal variances)
      - Cluster support (`>= 5` clusters full 2-df; `>= 4` clusters reduced 1-cell) + effective Wald df == 2
      - Strict separation of `aug_cluster_joint_2df_p` vs `aug_cluster_reduced_1cell_p`
    """
    from .episodes import _to_strict_bool, _validate_aligned_series, _validate_equal_length
    _validate_aligned_series(y=y, rx_s=rx_s, ad_s=ad_s, X_s=X_s, cl_g=cl_g)
    y = _to_strict_bool(y, "y").astype(float)
    rx_s = _to_strict_bool(rx_s, "rx_s").astype(int)
    ad_s = _to_strict_bool(ad_s, "ad_s").astype(int)
    X_s = np.asarray(X_s, dtype=float)
    cl_g = np.asarray(cl_g)
    if X_s.ndim == 1:
        X_s = X_s.reshape(-1, 1)
    _validate_equal_length(y=y, rx_s=rx_s, ad_s=ad_s, cl_g=cl_g)
    if len(X_s) != len(y):
        raise ValueError(f"X_s row count ({len(X_s)}) must match y length ({len(y)}).")

    out = {
        "crude_delta_rd_pp": np.nan,
        "adj_delta_rd_pp": np.nan,
        "rel_mag_reduction_pct": np.nan,
        "sign_reversed": np.nan,
        "aug_cluster_joint_2df_p": np.nan,
        "aug_cluster_reduced_1cell_p": np.nan,
        "aug_fp_log_or": np.nan,
        "aug_fp_cluster_p": np.nan,
        "aug_fn_log_or": np.nan,
        "aug_fn_cluster_p": np.nan,
        "residual_diagnostic_status": "NOT_APPLICABLE",
        "reduced_branch": None,
    }
    if len(y) < 100:
        out["residual_diagnostic_status"] = "INSUFFICIENT_SAMPLE"
        return out
    if len(np.unique(y[np.isfinite(y)])) < 2:
        out["residual_diagnostic_status"] = "SINGLE_OUTCOME_CLASS"
        return out

    m11 = (rx_s == 1) & (ad_s == 1)
    m10 = (rx_s == 1) & (ad_s == 0)
    m01 = (rx_s == 0) & (ad_s == 1)
    m00 = (rx_s == 0) & (ad_s == 0)
    c11, c10, c01, c00 = int(m11.sum()), int(m10.sum()), int(m01.sum()), int(m00.sum())

    def _cell_both_outcomes(mask: np.ndarray) -> bool:
        return int((y[mask] == 1).sum()) >= 2 and int((y[mask] == 0).sum()) >= 2

    if (c10 + c01) == 0:
        out["residual_diagnostic_status"] = "NOT_APPLICABLE_NO_DISCORDANCE"
        return out
    if min(c11, c00) < min_comparator or not (_cell_both_outcomes(m11) and _cell_both_outcomes(m00)):
        out["residual_diagnostic_status"] = "INSUFFICIENT_COMPARATOR_OR_SEPARATION"
        return out
    if max(c10, c01) < min_discordant:
        out["residual_diagnostic_status"] = "INSUFFICIENT_DISCORDANCE"
        return out

    fp_ok = (c10 >= min_discordant) and _cell_both_outcomes(m10)
    fn_ok = (c01 >= min_discordant) and _cell_both_outcomes(m01)
    fp_sep = (c10 >= min_discordant) and (not _cell_both_outcomes(m10))
    fn_sep = (c01 >= min_discordant) and (not _cell_both_outcomes(m01))
    if (fp_sep and not fn_ok) or (fn_sep and not fp_ok) or (fp_sep and fn_sep):
        out["residual_diagnostic_status"] = "SEPARATION_IN_DISCORDANT_CELL"
        return out
    if not (fp_ok or fn_ok):
        out["residual_diagnostic_status"] = "INSUFFICIENT_DISCORDANT_EVENTS"
        return out

    def _is_estimable(X_mat: np.ndarray, R_mat: np.ndarray) -> bool:
        r_x = int(np.linalg.matrix_rank(X_mat, tol=1e-10))
        r_xr = int(np.linalg.matrix_rank(np.vstack([X_mat, R_mat]), tol=1e-10))
        return r_xr == r_x

    def _cov_pd_rank_ok(C_mat: np.ndarray, expected_df: int) -> bool:
        if not np.all(np.isfinite(C_mat)):
            return False
        C_sym = 0.5 * (C_mat + C_mat.T)
        if not np.all(np.diag(C_sym) > 1e-12):
            return False
        eigvals = np.linalg.eigvalsh(C_sym)
        if float(eigvals.min()) <= 1e-12:
            return False
        return int(np.linalg.matrix_rank(C_sym, tol=1e-10)) == expected_df

    try:
        crude_drd = float((y[ad_s == 1].mean() - y[ad_s == 0].mean()) - (y[rx_s == 1].mean() - y[rx_s == 0].mean())) * 100.0
        is_full_2df = bool(fp_ok and fn_ok)

        # Pre-check exact row-space estimability BEFORE fitting ( aliased-covariate counterexample!)
        if is_full_2df:
            n_cl_eff = int(pd.Series(cl_g).nunique())
            X_aug = np.column_stack([np.ones(len(y)), ad_s.astype(float), rx_s.astype(float), (ad_s * rx_s).astype(float), X_s])
            R = np.zeros((2, X_aug.shape[1])); R[0, 2] = 1.0; R[1, 3] = 1.0
            if (n_cl_eff < 5) or (not _is_estimable(X_aug, R)):
                out["residual_diagnostic_status"] = "RANK_DEFICIENT_OR_INSUFFICIENT_CLUSTERS"
                return out
        else:
            sub_mask = (ad_s == 0) if fp_ok else (ad_s == 1)
            n_cl_eff = int(pd.Series(cl_g[sub_mask]).nunique())
            X_red = np.column_stack([np.ones(int(sub_mask.sum())), rx_s[sub_mask].astype(float), X_s[sub_mask]])
            R_red = np.zeros((1, X_red.shape[1])); R_red[0, 1] = 1.0
            if (n_cl_eff < 4) or (not _is_estimable(X_red, R_red)):
                out["residual_diagnostic_status"] = "RANK_DEFICIENT_OR_INSUFFICIENT_CLUSTERS"
                return out

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            fit_ad = sm.GLM(y, np.column_stack([np.ones(len(y)), ad_s.astype(float), X_s]), family=sm.families.Binomial()).fit()
            fit_rx = sm.GLM(y, np.column_stack([np.ones(len(y)), rx_s.astype(float), X_s]), family=sm.families.Binomial()).fit()

            fp_lor, fp_p, fn_lor, fn_p = np.nan, np.nan, np.nan, np.nan
            if is_full_2df:
                fit_aug = sm.GLM(y, X_aug, family=sm.families.Binomial()).fit(cov_type="cluster", cov_kwds={"groups": cl_g})
                cov_mat = np.asarray(fit_aug.cov_params(), dtype=float)
                c_mat = R @ cov_mat @ R.T
                wt = fit_aug.wald_test(R, scalar=True)
                _raw_df = getattr(wt, "df_num", None)
                if _raw_df is None:
                    _raw_df = getattr(wt, "df_denom", None)
                wt_df = int(round(float(_raw_df))) if _raw_df is not None else 0
                test_p = float(wt.pvalue)
                c_fn = np.zeros(X_aug.shape[1]); c_fn[2] = -1.0; c_fn[3] = -1.0
                v_fn = float(c_fn @ cov_mat @ c_fn)
                rank_ok = _cov_pd_rank_ok(c_mat, 2) and (wt_df == 2) and np.isfinite(v_fn) and (v_fn > 1e-12)
                if rank_ok:
                    fp_lor = float(fit_aug.params[2])
                    fp_p = float(fit_aug.pvalues[2])
                    fn_lor = float(c_fn @ fit_aug.params)
                    fn_p = float(2.0 * (1.0 - stats.norm.cdf(abs(fn_lor) / math.sqrt(v_fn))))
            else:
                fit_aug = sm.GLM(y[sub_mask], X_red, family=sm.families.Binomial()).fit(cov_type="cluster", cov_kwds={"groups": cl_g[sub_mask]})
                cov_mat = np.asarray(fit_aug.cov_params(), dtype=float)
                c_mat = R_red @ cov_mat @ R_red.T
                test_p = float(fit_aug.pvalues[1])
                rank_ok = _cov_pd_rank_ok(c_mat, 1)
                if rank_ok:
                    if fp_ok:
                        fp_lor = float(fit_aug.params[1])
                        fp_p = test_p
                        out["reduced_branch"] = "FP_ONLY"
                    else:
                        fn_lor = float(-fit_aug.params[1])
                        fn_p = test_p
                        out["reduced_branch"] = "FN_ONLY"

        sep_warn = any(any(kw in str(w.message).lower() for kw in ("separation", "overflow")) for w in caught)
        rank_warn = any(any(kw in str(w.message).lower() for kw in ("rank", "singular", "covariance of constraints")) for w in caught)
        all_params = np.concatenate([np.asarray(f.params, dtype=float) for f in (fit_ad, fit_rx, fit_aug)])
        all_bse = np.concatenate([np.asarray(f.bse, dtype=float) for f in (fit_ad, fit_rx, fit_aug)])
        max_beta = float(np.max(np.abs(all_params))) if np.all(np.isfinite(all_params)) else float("inf")
        max_bse = float(np.max(np.abs(all_bse))) if np.all(np.isfinite(all_bse)) else float("inf")

        if (
            not (fit_ad.converged and fit_rx.converged and fit_aug.converged)
            or sep_warn
            or max_beta > 15.0
            or max_bse > 50.0
            or not np.isfinite(test_p)
        ):
            out["residual_diagnostic_status"] = "SEPARATION_OR_NONCONVERGENCE"
            return out
        if (not rank_ok) or rank_warn:
            out["residual_diagnostic_status"] = "RANK_DEFICIENT_OR_INSUFFICIENT_CLUSTERS"
            return out

        X1 = np.column_stack([np.ones(len(y)), np.ones(len(y)), X_s])
        X0 = np.column_stack([np.ones(len(y)), np.zeros(len(y)), X_s])
        adj_drd = float(((fit_ad.predict(X1) - fit_ad.predict(X0)) - (fit_rx.predict(X1) - fit_rx.predict(X0))).mean()) * 100.0
        out["crude_delta_rd_pp"] = round(crude_drd, 3)
        out["adj_delta_rd_pp"] = round(adj_drd, 3)
        out["rel_mag_reduction_pct"] = round(100.0 * (1.0 - abs(adj_drd) / abs(crude_drd)), 1) if abs(crude_drd) >= 0.25 else np.nan
        out["sign_reversed"] = bool((crude_drd != 0) and (adj_drd != 0) and (np.sign(crude_drd) != np.sign(adj_drd)))
        out["aug_fp_log_or"] = fp_lor
        out["aug_fp_cluster_p"] = fp_p
        out["aug_fn_log_or"] = fn_lor
        out["aug_fn_cluster_p"] = fn_p
        if is_full_2df:
            out["aug_cluster_joint_2df_p"] = test_p
            out["residual_diagnostic_status"] = "ESTIMATED_FULL_2DF_DETECTED" if test_p < 0.05 else "ESTIMATED_FULL_2DF_NOT_DETECTED"
        else:
            out["aug_cluster_reduced_1cell_p"] = test_p
            out["residual_diagnostic_status"] = "ESTIMATED_REDUCED_1CELL_DETECTED" if test_p < 0.05 else "ESTIMATED_REDUCED_1CELL_NOT_DETECTED"
        return out
    except Exception as exc:
        out["residual_diagnostic_status"] = f"MODEL_FAILED ({type(exc).__name__})"
        return out


def audit_exposure(
    reconciled_df: pd.DataFrame,
    *,
    cohort_df: Optional[pd.DataFrame] = None,
    outcome_col: Optional[str] = None,
    covariates: Optional[Sequence[str]] = None,
    id_col: str = "hadm_id",
    subject_id_col: Optional[str] = None,
    in_high_emar_era_col: Optional[str] = None,
    adm_yr_lo_col: Optional[str] = None,
    adm_yr_hi_col: Optional[str] = None,
    anchor_year_group_col: Optional[str] = None,
    anchor_year_col: Optional[str] = None,
    admittime_col: str = "admittime",
    high_emar_min_year: int = 2017,
) -> pd.DataFrame:
    work = reconciled_df.copy()
    if not work.empty and work.duplicated(subset=[id_col, "drug"]).any():
        raise ValueError(f"reconciled_df contains duplicate ({id_col}, drug) rows.")
    era_warning = "Not_Checked"

    if outcome_col is not None or covariates is not None:
        if cohort_df is None:
            raise ValueError("`cohort_df` must be provided when `outcome_col` or `covariates` is requested.")
        if outcome_col is not None and outcome_col not in cohort_df.columns:
            raise KeyError(f"Requested outcome_col='{outcome_col}' not found in cohort_df")
        if covariates is not None:
            missing_covs = [c for c in covariates if c not in cohort_df.columns]
            if missing_covs:
                raise KeyError(f"Requested covariates missing from cohort_df: {missing_covs}")
        # Validate strict binary {0, 1} outcome domain BEFORE any sample-size exit
        if outcome_col is not None:
            y_all = cohort_df[outcome_col].dropna()
            bad_vals = []
            for v in y_all.unique():
                if isinstance(v, (bool, np.bool_)):
                    continue
                if isinstance(v, (int, np.integer, float, np.floating)) and float(v) in (0.0, 1.0):
                    continue
                bad_vals.append(v)
            if bad_vals:
                raise ValueError(f"outcome_col='{outcome_col}' must be strictly binary {{0, 1}}; invalid values: {bad_vals[:5]}")

    if cohort_df is not None:
        if id_col not in cohort_df.columns:
            raise KeyError(f"Column '{id_col}' not found in cohort_df")
        if cohort_df[id_col].isna().any():
            raise ValueError(f"cohort_df contains null identifiers in id_col='{id_col}'")
        if cohort_df[id_col].duplicated().any():
            raise ValueError(f"cohort_df contains duplicate identifiers in id_col='{id_col}' (cannot merge safely).")
        if any(x is not None for x in [in_high_emar_era_col, adm_yr_lo_col, anchor_year_group_col, anchor_year_col]):
            # Require complete calendar linkage across ALL unique reconciled cohort IDs
            if not work.empty:
                uniq_ids = pd.DataFrame({id_col: work[id_col].drop_duplicates().to_numpy()})
                era_df = uniq_ids.merge(cohort_df, on=id_col, how="left")
            else:
                era_df = cohort_df.iloc[0:0]
            era_warning = _evaluate_mimic_calendar_era(
                era_df,
                in_high_emar_era_col=in_high_emar_era_col,
                adm_yr_lo_col=adm_yr_lo_col,
                adm_yr_hi_col=adm_yr_hi_col,
                anchor_year_group_col=anchor_year_group_col,
                anchor_year_col=anchor_year_col,
                admittime_col=admittime_col,
                high_emar_min_year=high_emar_min_year,
            )

        merge_cols = [id_col]
        for c in ([outcome_col] if outcome_col else []) + (list(covariates) if covariates else []) + ([subject_id_col] if subject_id_col else []):
            if c is not None and c not in merge_cols:
                if c not in cohort_df.columns:
                    raise KeyError(f"Column '{c}' not found in cohort_df")
                merge_cols.append(c)
        if len(merge_cols) > 1:
            work = work.merge(cohort_df[merge_cols], on=id_col, how="left", validate="many_to_one")

    rows = []
    if work.empty:
        empty_cols = [
            "drug", "n_cohort", "n_rx", "n_admin", "n_concordant", "n_order_no_obs_admin",
            "n_admin_no_matched_rx", "no_exposure_detected", "p_pos", "r1_order_no_obs_admin_pct",
            "r2_admin_no_matched_rx_pct", "observed_agreement", "cohen_kappa",
            "median_evidence_shift_hr", "pct_shift_gt_1h", "raw_route_unresolved_pct",
            "resolved_route_unresolved_pct", "any_event_unresolved_pct", "route_qc_tier",
            "era_coverage_warning",
        ]
        if outcome_col is not None and covariates is not None:
            empty_cols += [
                "diag_n_complete", "diag_n_excluded_missing", "crude_delta_rd_pp",
                "adj_delta_rd_pp", "rel_mag_reduction_pct", "sign_reversed",
                "aug_cluster_joint_2df_p", "aug_cluster_reduced_1cell_p",
                "residual_diagnostic_status",
            ]
        return pd.DataFrame(columns=empty_cols)
    from .episodes import _to_strict_bool
    for drug, g in work.groupby("drug", sort=True):
        rx = _to_strict_bool(g["rx_exposed"], "rx_exposed").astype(int)
        ad = _to_strict_bool(g["admin_exposed"], "admin_exposed").astype(int)
        n11 = int(((rx == 1) & (ad == 1)).sum())
        n10 = int(((rx == 1) & (ad == 0)).sum())
        n01 = int(((rx == 0) & (ad == 1)).sum())
        n_rx = n11 + n10
        n_ad = n11 + n01
        n_union = n11 + n10 + n01

        r1 = round(100.0 * n10 / n_rx, 2) if n_rx > 0 else np.nan
        r2 = round(100.0 * n01 / n_ad, 2) if n_ad > 0 else np.nan
        p_pos = round(2.0 * n11 / (2.0 * n11 + n10 + n01), 4) if (2 * n11 + n10 + n01) > 0 else np.nan
        kappa, po = _cohen_kappa_and_po(rx, ad)

        shifts = g.loc[(rx == 1) & (ad == 1), "evidence_minus_rx_window_hr"].dropna()
        med_shift = round(float(shifts.median()), 2) if len(shifts) > 0 else np.nan
        pct_gt1h = round(100.0 * float((shifts.abs() > 1.0).mean()), 2) if len(shifts) > 0 else np.nan

        # Route ascertainment QC checks ANY unresolved event (not just first primary route)
        if n_union == 0:
            raw_unres_pct = np.nan
            res_unres_pct = np.nan
            any_ev_unres_pct = np.nan
            qc_tier_str = "NA (No exposed observations)"
        else:
            exp_g = g.loc[(rx == 1) | (ad == 1)]
            raw_s = exp_g["primary_route_raw"] if "primary_route_raw" in exp_g.columns else exp_g["primary_route"]
            res_s = exp_g["primary_route"]
            raw_unres_pct = round(100.0 * float((raw_s.isna() | raw_s.isin(_UNRESOLVED_ROUTES)).mean()), 2)
            res_unres_pct = round(100.0 * float((res_s.isna() | res_s.isin(_UNRESOLVED_ROUTES)).mean()), 2)
            if "any_unresolved_route" in exp_g.columns:
                any_ev_unres_pct = round(100.0 * float((exp_g["any_unresolved_route"].fillna(False).astype(bool) | res_s.isna() | res_s.isin(_UNRESOLVED_ROUTES)).mean()), 2)
            else:
                any_ev_unres_pct = res_unres_pct
            qc = classify_route_qc_tier(any_ev_unres_pct)
            qc_tier_str = f"{qc['tier']} ({qc['label']})"

        row = {
            "drug": drug,
            "n_cohort": len(g),
            "n_rx": n_rx,
            "n_admin": n_ad,
            "n_concordant": n11,
            "n_order_no_obs_admin": n10,
            "n_admin_no_matched_rx": n01,
            "no_exposure_detected": bool(n_union == 0),
            "p_pos": p_pos,
            "r1_order_no_obs_admin_pct": r1,
            "r2_admin_no_matched_rx_pct": r2,
            "observed_agreement": round(po, 4) if np.isfinite(po) else np.nan,
            "cohen_kappa": round(kappa, 4) if np.isfinite(kappa) else np.nan,
            "median_evidence_shift_hr": med_shift,
            "pct_shift_gt_1h": pct_gt1h,
            "raw_route_unresolved_pct": raw_unres_pct,
            "resolved_route_unresolved_pct": res_unres_pct,
            "any_event_unresolved_pct": any_ev_unres_pct,
            "route_qc_tier": qc_tier_str,
            "era_coverage_warning": era_warning,
        }

        # Exploratory cluster-robust augmented residual diagnostic via shared engine/v2_41 helper
        if outcome_col is not None and covariates is not None:
            cov_use = list(covariates)
            cl_col = subject_id_col if subject_id_col else id_col
            sub = g[list(dict.fromkeys([cl_col, outcome_col, "rx_exposed", "admin_exposed"] + cov_use))].dropna().copy()
            X_r = sub[cov_use].astype(float).to_numpy() if len(sub) > 0 else np.empty((0, len(cov_use)))
            if len(sub) > 0:
                sd = np.where(X_r.std(axis=0) > 1e-9, X_r.std(axis=0), 1.0)
                X_s = (X_r - X_r.mean(axis=0)) / sd
            else:
                X_s = X_r
            res_diag = run_clustered_residual_diagnostic(
                sub[outcome_col].astype(float).to_numpy() if len(sub) > 0 else np.array([]),
                sub["rx_exposed"].astype(int).to_numpy() if len(sub) > 0 else np.array([], dtype=int),
                sub["admin_exposed"].astype(int).to_numpy() if len(sub) > 0 else np.array([], dtype=int),
                X_s,
                sub[cl_col].to_numpy() if len(sub) > 0 else np.array([]),
                min_comparator=20,
                min_discordant=10,
            )
            row.update({
                "diag_n_complete": len(sub),
                "diag_n_excluded_missing": int(len(g) - len(sub)),
                "crude_delta_rd_pp": res_diag["crude_delta_rd_pp"],
                "adj_delta_rd_pp": res_diag["adj_delta_rd_pp"],
                "rel_mag_reduction_pct": res_diag["rel_mag_reduction_pct"],
                "sign_reversed": res_diag["sign_reversed"],
                "aug_cluster_joint_2df_p": res_diag["aug_cluster_joint_2df_p"],
                "aug_cluster_reduced_1cell_p": res_diag["aug_cluster_reduced_1cell_p"],
                "residual_diagnostic_status": res_diag["residual_diagnostic_status"],
            })

        rows.append(row)

    return pd.DataFrame(rows)
