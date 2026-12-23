"""
Literature & Ecosystem Audit v2.0 — Stage 1:
1. Full paginated Europe PMC universe of 2023-2026 Open-Access MIMIC-IV articles
   (excluding reviews/preprints/editorials), saved reproducibly with zero truncation.
2. Strict Title/Abstract drug-exposure candidate pre-filter (saving both full universe
   and candidate sampling frame + fixed-seed shuffled screening queue for PRISMA flow).
3. Immutable 40-char Commit SHA audit of the 7 major open-source MIMIC-IV pipelines
   with SHA-256 content hashes, explicit HTTP status logging, and exact matching lines.
"""

from __future__ import annotations
import os

import hashlib
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
import pandas as pd

OUT_DIR = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/literature_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "rx2mar-audit/2.0 (academic informatics audit)"}


def http_get(url: str, params: dict | None = None, timeout: int = 30) -> tuple[int, bytes]:
    if params:
        url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers=HEADERS)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return int(resp.status), resp.read()
    except urllib.error.HTTPError as e:
        return int(e.code), b""
    except Exception:
        return -1, b""


def fetch_europepmc_universe() -> pd.DataFrame:
    """Paginate completely through ALL 2023-2026 OA articles mentioning MIMIC-IV."""
    base_url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    query = '("MIMIC-IV" OR "MIMIC IV") AND PUB_YEAR:[2023 TO 2026] AND OPEN_ACCESS:Y'
    cursor = "*"
    rows = []
    page = 0
    total_hit = None

    print("[Stage 1A] Paginating complete 2023-2026 OA MIMIC-IV universe from Europe PMC...", flush=True)
    while True:
        page += 1
        params = {
            "query": query,
            "resultType": "core",
            "format": "json",
            "pageSize": 1000,
            "cursorMark": cursor,
        }
        status_code, body = http_get(base_url, params=params, timeout=30)
        if status_code != 200:
            raise RuntimeError(f"Europe PMC HTTP {status_code} on page {page}")
        data = json.loads(body.decode("utf-8"))
        if total_hit is None:
            total_hit = int(data.get("hitCount", 0))
            print(f"  Europe PMC hitCount = {total_hit:,}", flush=True)

        results = data.get("resultList", {}).get("result", [])
        if not results:
            break

        for rec in results:
            pub_types = rec.get("pubTypeList", {}).get("pubType", [])
            pub_type_str = "; ".join(pub_types) if isinstance(pub_types, list) else str(pub_types)
            jinfo = rec.get("journalInfo", {}) or {}
            jtitle = (jinfo.get("journal", {}) or {}).get("title", "")
            rows.append({
                "source": rec.get("source", ""),
                "id": rec.get("id", ""),
                "pmid": rec.get("pmid", ""),
                "pmcid": rec.get("pmcid", ""),
                "doi": rec.get("doi", ""),
                "pub_year": int(rec.get("pubYear", 0) or 0),
                "journal": jtitle,
                "pub_types": pub_type_str,
                "is_preprint": int(rec.get("source", "") == "PPR" or "preprint" in pub_type_str.lower()),
                "is_review_or_editorial": int(any(k in pub_type_str.lower() for k in ["review", "editorial", "letter", "comment", "erratum", "retracted", "protocol"])),
                "has_suppl": str(rec.get("hasSuppl", "")),
                "title": rec.get("title", "") or "",
                "abstract": rec.get("abstractText", "") or "",
            })

        next_cursor = data.get("nextCursorMark")
        print(f"  Page {page}: fetched {len(results)} (cumulative {len(rows):,})", flush=True)
        if not next_cursor or next_cursor == cursor:
            break
        cursor = next_cursor
        time.sleep(0.2)

    df = pd.DataFrame(rows)
    # Deduplicate by PMCID/PMID/DOI preferring peer-reviewed over preprint
    df = df.sort_values(["is_preprint", "pub_year"], ascending=[True, False])
    df = df[df["pmcid"].astype(str).str.startswith("PMC")].copy()
    df = df.drop_duplicates(subset=["pmcid"], keep="first").reset_index(drop=True)
    # Also deduplicate identical normalized titles
    df["_norm_title"] = df["title"].str.lower().str.replace(r"[^a-z0-9]+", " ", regex=True).str.strip()
    df = df.drop_duplicates(subset=["_norm_title"], keep="first").drop(columns=["_norm_title"]).reset_index(drop=True)
    df.to_parquet(OUT_DIR / "epmc_mimic4_oa_universe_2023_2026.parquet", index=False)
    print(f"  Saved deduplicated PMC-OA universe: N={len(df):,} articles", flush=True)
    return df


# Specific pharmacological / drug-therapy terms in TITLE (high precision for true medication exposure studies)
DRUG_TITLE_REGEX = re.compile(
    r"\b("
    r"vancomycin|piperacillin|tazobactam|cefepime|meropenem|antibiotic|antimicrobial|"
    r"heparin|enoxaparin|warfarin|apixaban|rivaroxaban|anticoagula\w*|thromboprophylaxis|antiplatelet|aspirin|clopidogrel|"
    r"insulin|metformin|sglt2|glp-1|sulfonylurea|statin|atorvastatin|rosuvastatin|simvastatin|pravastatin|"
    r"norepinephrine|epinephrine|vasopressin|phenylephrine|dopamine|dobutamine|vasopressor|inotrope|"
    r"furosemide|torsemide|bumetanide|spironolactone|diuretic|acetazolamide|"
    r"dexmedetomidine|propofol|midazolam|fentanyl|morphine|opioid|ketamine|haloperidol|sedati\w*|"
    r"corticosteroid|steroid|hydrocortisone|dexamethasone|methylprednisolone|prednisone|fludrocortisone|"
    r"beta-blocker|beta blocker|metoprolol|esmolol|carvedilol|bisoprolol|amiodarone|digoxin|calcium channel blocker|"
    r"ace inhibitor|arb\b|raas|lisinopril|losartan|sacubitril|"
    r"acetaminophen|paracetamol|nsaid|ibuprofen|ketorolac|proton pump inhibitor|ppi\b|omeprazole|pantoprazole|famotidine|"
    r"albumin|magnesium sulfate|potassium supplementation|thiamine|vitamin c|ascorbic acid|"
    r"tacrolimus|cyclosporine|phenytoin|valproate|levetiracetam|carbamazepine|"
    r"tranexamic acid|nitroglycerin|nicardipine|clevidipine|hydralazine|labetalol|milrinone|"
    r"sildenafil|colchicine|allopurinol|gabapentin|sertraline|ssri|antidepressant|"
    r"medication\w*|pharmacotherap\w*|drug exposure|prescrib\w*"
    r")\b",
    re.I,
)

# Exclude pure lab-ratio / serum electrolyte biomarker titles that mention "insulin resistance" or "potassium ratio"
NON_DRUG_TITLE_EXCLUDE = re.compile(
    r"(glucose[- ]to[- ]potassium|potassium[- ]to[- ]|tyg|triglyceride[- ]glucose|homa-ir|insulin resistance|"
    r"estimated glucose disposal|stress hyperglycemia ratio|serum potassium|hypokalemia|hyperkalemia|"
    r"urine output|serum phosphate|serum calcium|serum magnesium|serum albumin(?! infusion| administration| therapy| treatment| use)|"
    r"albumin[- ]to[- ]|bilirubin[- ]to[- ]|lactate[- ]to[- ]|neutrophil|red cell distribution|platelet[- ]to[- ])",
    re.I,
)


def build_screening_queue(df: pd.DataFrame) -> pd.DataFrame:
    """Create transparent, reproducible, fixed-seed shuffled screening queue of peer-reviewed drug-candidate papers."""
    peer = df[(df["is_preprint"] == 0) & (df["is_review_or_editorial"] == 0)].copy()
    has_drug_title = peer["title"].apply(lambda t: bool(DRUG_TITLE_REGEX.search(str(t))))
    excluded_biomarker = peer["title"].apply(lambda t: bool(NON_DRUG_TITLE_EXCLUDE.search(str(t))))
    cand = peer[has_drug_title & ~excluded_biomarker].copy()

    # Fixed-seed random permutation of ALL candidates
    cand = cand.sample(frac=1.0, random_state=20260412).reset_index(drop=True)
    cand.insert(0, "queue_rank", range(1, len(cand) + 1))

    summary = {
        "total_oa_mimic4_2023_2026": int(len(df)),
        "peer_reviewed_original_non_review": int(len(peer)),
        "title_drug_keyword_match": int(has_drug_title.sum()),
        "title_excluded_biomarker_ratio": int((has_drug_title & excluded_biomarker).sum()),
        "clean_screening_candidate_pool": int(len(cand)),
        "random_seed": 20260412,
    }
    print("[Stage 1B] Sampling frame PRISMA summary:", json.dumps(summary, indent=2), flush=True)
    (OUT_DIR / "sampling_frame_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    cand.to_csv(OUT_DIR / "drug_candidate_screening_queue.csv", index=False)
    # Save first 160 candidates' compact metadata (Title + Abstract) for dual independent eligibility screening
    cand.head(160)[["queue_rank", "pmcid", "pmid", "pub_year", "journal", "has_suppl", "title", "abstract"]].to_json(
        OUT_DIR / "screening_batch_top160.json", orient="records", indent=2, force_ascii=False
    )
    return cand


# ==============================================================================
# Stage 1C: Immutable Full 40-char Commit SHA Audit of 7 Open-Source Ecosystems
# ==============================================================================
ECOSYSTEM_TARGETS = [
    {
        "repo": "MIT-LCP/mimic-code",
        "branch": "main",
        "intended_product": "Official database build scripts & ICU derived concept views (SQL)",
        "files": [
            "mimic-iv/concepts/medication/antibiotic.sql",
            "mimic-iv/concepts/medication/vasoactive_agent.sql",
            "mimic-iv/concepts/medication/norepinephrine.sql",
            "mimic-iv/concepts/medication/neuroblock.sql",
            "mimic-iv/concepts/medication/acei.sql",
            "mimic-iv/concepts/medication/nsaid.sql",
            "mimic-iv/buildmimic/postgres/load.sql",
        ],
    },
    {
        "repo": "OHDSI/MIMIC",
        "branch": "main",
        "intended_product": "OMOP CDM v5.3 ETL mapping prescriptions/pharmacy with explicit prescription provenance",
        "files": [
            "etl/etl/lk_drug.sql",
            "etl/etl/cdm_drug_exposure.sql",
        ],
    },
    {
        "repo": "sunlabuiuc/PyHealth",
        "branch": "master",
        "intended_product": "Clinical ML benchmarking library (standardized patient-event dataset loaders)",
        "files": [
            "pyhealth/datasets/mimic4.py",
        ],
    },
    {
        "repo": "eth-mds/ricu",
        "branch": "main",
        "intended_product": "R ICU clinical concept library harmonized across MIMIC/eICU/HiRID/AUMCdb",
        "files": [
            "inst/extdata/config/data-sources.json",
            "inst/extdata/config/concept-dict.json",
        ],
    },
    {
        "repo": "healthylaife/MIMIC-IV-Data-Pipeline",
        "branch": "main",
        "intended_product": "Cohort extraction & ML feature engineering pipeline for MIMIC-IV",
        "files": [
            "preprocessing/day_intervals_preproc/day_intervals_cohort.py",
            "model/data_generation.py",
            "model/data_generation_icu.py",
        ],
    },
    {
        "repo": "Common-Longitudinal-ICU-data-Format/CLIF-MIMIC",
        "branch": "main",
        "intended_product": "Common Longitudinal ICU Data Format (CLIF) ETL focused on ICU medication administration",
        "files": [
            "src/tables/medication_admin.py",
            "src/utils.py",
        ],
    },
    {
        "repo": "Medical-Event-Data-Standard/MIMIC_IV_MEDS",
        "branch": "main",
        "intended_product": "MEDS standardized raw event stream preserving all eMAR statuses & ICU inputs for downstream phenotyping",
        "files": [
            "src/MIMIC_IV_MEDS/event_configs.yaml",
        ],
    },
]

TABLE_PATS = {
    "prescriptions": re.compile(r"\bprescriptions\b", re.I),
    "pharmacy": re.compile(r"\bpharmacy\b", re.I),
    "poe": re.compile(r"\bpoe(_detail)?\b", re.I),
    "emar": re.compile(r"\bemar(_detail)?\b", re.I),
    "inputevents": re.compile(r"\binputevents\b", re.I),
    "pyxis": re.compile(r"\bpyxis\b", re.I),
}


def audit_ecosystems_full_sha() -> pd.DataFrame:
    print("\n[Stage 1C] Auditing 7 open-source MIMIC-IV codebases pinned to immutable 40-char commit SHAs...", flush=True)
    file_evidence = []
    repo_summary = []

    for spec in ECOSYSTEM_TARGETS:
        repo = spec["repo"]
        br = spec["branch"]
        # Resolve exact 40-char commit SHA
        sha_url = f"https://api.github.com/repos/{repo}/commits/{br}"
        sc, body = http_get(sha_url, timeout=20)
        if sc != 200:
            print(f"  WARN {repo} SHA lookup HTTP {sc}", flush=True)
            full_sha = "LOOKUP_FAILED"
            commit_date = ""
        else:
            j = json.loads(body.decode("utf-8"))
            full_sha = j["sha"]
            commit_date = j.get("commit", {}).get("committer", {}).get("date", "")

        # Also list repo tree via full SHA for medication-relevant paths if any target file 404s
        agg_tables = {k: False for k in TABLE_PATS}
        agg_concept_emar = False
        n_ok = 0
        n_fail = 0

        for fp in spec["files"]:
            raw_url = f"https://raw.githubusercontent.com/{repo}/{full_sha}/{fp}"
            status, body = http_get(raw_url, timeout=25)
            if status == 200:
                n_ok += 1
                txt = body.decode("utf-8", errors="replace")
                sha256 = hashlib.sha256(txt.encode("utf-8", errors="ignore")).hexdigest()
                lines = txt.splitlines()
                hits = {}
                for tname, pat in TABLE_PATS.items():
                    matched_lns = [i + 1 for i, ln in enumerate(lines) if pat.search(ln)]
                    hits[tname] = matched_lns[:15]
                    if matched_lns:
                        # Exclude pure build/load scripts from concept-level medication extraction flag
                        is_build_script = "buildmimic" in fp.lower()
                        if not is_build_script:
                            agg_tables[tname] = True
                            if tname == "emar":
                                agg_concept_emar = True
                # Check if emar event_txt filtering exists
                filters_emar_not_given = bool(re.search(r"event_txt|Not Given|Administered", txt, re.I)) and bool(hits["emar"])
                file_evidence.append({
                    "repo": repo,
                    "full_sha": full_sha,
                    "commit_date": commit_date,
                    "file_path": fp,
                    "raw_url": raw_url,
                    "http_status": status,
                    "sha256": sha256,
                    "n_lines": len(lines),
                    "is_build_loader_only": int("buildmimic" in fp.lower()),
                    "filters_emar_event_txt": int(filters_emar_not_given),
                    "matched_lines_json": json.dumps({k: v for k, v in hits.items() if v}),
                })
            else:
                n_fail += 1
                file_evidence.append({
                    "repo": repo,
                    "full_sha": full_sha,
                    "commit_date": commit_date,
                    "file_path": fp,
                    "raw_url": raw_url,
                    "http_status": status,
                    "sha256": "",
                    "n_lines": 0,
                    "is_build_loader_only": 0,
                    "filters_emar_event_txt": 0,
                    "matched_lines_json": "{}",
                })

        repo_summary.append({
            "repo": repo,
            "branch": br,
            "full_sha": full_sha,
            "commit_date": commit_date,
            "files_fetched_ok": n_ok,
            "files_failed": n_fail,
            "concept_uses_prescriptions": agg_tables["prescriptions"],
            "concept_uses_pharmacy": agg_tables["pharmacy"],
            "concept_uses_poe": agg_tables["poe"],
            "concept_uses_emar": agg_concept_emar,
            "concept_uses_inputevents": agg_tables["inputevents"],
            "concept_uses_pyxis": agg_tables["pyxis"],
            "intended_product": spec["intended_product"],
        })
        print(f"  {repo} @{full_sha[:10]} (ok={n_ok}, fail={n_fail}) -> rx={agg_tables['prescriptions']}, emar={agg_concept_emar}, inp={agg_tables['inputevents']}", flush=True)

    df_ev = pd.DataFrame(file_evidence)
    df_sum = pd.DataFrame(repo_summary)
    df_ev.to_csv(OUT_DIR / "ecosystem_v2_file_provenance.csv", index=False)
    df_sum.to_csv(OUT_DIR / "ecosystem_v2_summary.csv", index=False)
    return df_sum


if __name__ == "__main__":
    uni = fetch_europepmc_universe()
    build_screening_queue(uni)
    audit_ecosystems_full_sha()
    print("\nStage 1 complete!", flush=True)
