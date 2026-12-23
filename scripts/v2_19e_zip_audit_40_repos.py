"""
Pillar 5 (Step 3b): Blazing-Fast Zero-Rate-Limit GitHub/GitLab ZIP Archive Repo Audit
Reads the 80/80 XML-extracted studies from `tierA_repo_audit_results.csv` (zero re-fetching XML!).
Downloads `https://github.com/{owner}/{repo}/archive/HEAD.zip` via Python urllib (standard TLS),
reads exact 40-char Commit SHA directly from GitHub's ZIP comment (`zf.comment`), unpacks code files
into `outputs/replication_v2/cloned_repos/`, and scans EVERY `.sql`/`.py`/`.R`/`.ipynb`/`.Rmd` file!
"""
from __future__ import annotations
import os

import io
import json
import re
import time
import urllib.request
import zipfile
from pathlib import Path
import pandas as pd

OUT_DIR = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/replication_v2"
CLONE_DIR = OUT_DIR / "cloned_repos"
CLONE_DIR.mkdir(parents=True, exist_ok=True)

CODE_EXTS = {".sql", ".py", ".r", ".ipynb", ".rmd", ".sh", ".yaml", ".yml", ".txt", ".md", ".jl", ".do", ".sas"}
INFRA_SLUGS = {
    "mit-lcp/mimic-code", "mitlcp/mimic-code", "mit-lcp/mimiccode", "mit-lcp/mimic-iv",
    "mit-lcp/mimic-iii", "mit-lcp/mimic-iv-ed", "mit-lcp/mimic-omop", "ohdsi/mimic",
    "eth-mds/ricu", "sunlabuiuc/pyhealth", "rvandewater/yaib", "rstudio/reticulate",
    "cran/tableone", "wesselb/neuralprocesses", "medical-event-data-standard/meds",
    "scikit-learn/scikit-learn", "pytorch/pytorch", "dmlc/xgboost", "shap/shap",
    "slundberg/shap", "huggingface/transformers", "tidyverse/tidyverse",
    "xuzhenxing2019/sepsis_subphenotype",  # secondary subphenotype ref in PMC12075795
}

TABLE_PATS = {
    "prescriptions": re.compile(r"\bprescriptions\b", re.I),
    "emar": re.compile(r"\bemar\b", re.I),
    "emar_detail": re.compile(r"\bemar_detail\b", re.I),
    "event_txt": re.compile(r"\bevent_txt\b", re.I),
    "not_given_filter": re.compile(r"not\s+given|sliding\s+scale|hold\s+dose", re.I),
    "inputevents": re.compile(r"\binputevents\b", re.I),
    "pharmacy": re.compile(r"\bpharmacy\b", re.I),
    "poe": re.compile(r"\bpoe\b", re.I),
    "pyxis": re.compile(r"\bpyxis\b", re.I),
    "mimiciv_schema": re.compile(r"mimiciv_(?:hosp|icu|derived|ed)|mimic_(?:hosp|icu|core)|hosp[/\\.]prescriptions|hosp[/\\.]emar|icu[/\\.]inputevents", re.I),
    "nwicu_schema": re.compile(r"\bnwicu\b|nw_hosp|nw_icu", re.I),
    "mimic3_only": re.compile(r"mimiciii|mimic_iii|mimic-iii", re.I),
    "cxr_or_notes": re.compile(r"mimic-cxr|mimic_cxr|radiology|discharge\.csv|noteevents", re.I),
}


def parse_repo_url(url: str) -> tuple[str, str, str]:
    """Return (kind, canonical_url, slug)."""
    u = url.strip().rstrip("/")
    m = re.match(r"https?://(?:www\.)?github\.com/([A-Za-z0-9_.\-]+)/([A-Za-z0-9_.\-]+)", u, re.I)
    if m:
        owner, repo = m.group(1), m.group(2).removesuffix(".git")
        slug = f"{owner}/{repo}".lower()
        if owner.lower() in {"topics", "orgs", "features", "marketplace", "explore", "settings", "login", "sponsors"}:
            return "ignore", u, ""
        if slug in INFRA_SLUGS or owner.lower() in {"mit-lcp", "mitlcp"}:
            return "infra", f"https://github.com/{owner}/{repo}", slug
        return "github", f"https://github.com/{owner}/{repo}", slug
    m = re.match(r"https?://(?:www\.)?gitlab\.com/([A-Za-z0-9_.\-]+)/([A-Za-z0-9_.\-]+)", u, re.I)
    if m:
        owner, repo = m.group(1), m.group(2).removesuffix(".git")
        return "gitlab", f"https://gitlab.com/{owner}/{repo}", f"{owner}/{repo}".lower()
    if "zenodo.org" in u.lower():
        return "zenodo", u, ""
    if "osf.io" in u.lower():
        return "osf", u, ""
    if "github.com" in u.lower():
        return "github_profile_only", u, ""
    return "other", u, ""


def audit_repo_zip(pmcid: str, url: str) -> dict:
    kind, canon, slug = parse_repo_url(url)
    res = {
        "repo_kind": kind,
        "repo_url": canon,
        "http_alive": False,
        "commit_sha": "",
        "files_total": 0,
        "code_files_scanned": 0,
        "has_extraction_code": False,
        "hits_json": "{}",
        "matched_files_sample": "",
        "error": "",
    }
    if kind in {"ignore", "infra", "github_profile_only"}:
        res["error"] = kind
        return res

    if kind in {"zenodo", "osf", "other"}:
        try:
            req = urllib.request.Request(canon, headers={"User-Agent": "rx2mar-audit"})
            with urllib.request.urlopen(req, timeout=15) as r:
                res["http_alive"] = (r.status == 200)
        except Exception as e:
            res["error"] = str(e)[:120]
        return res

    # Download ZIP archive directly (GitHub HEAD.zip or GitLab archive!)
    zip_urls = (
        [f"{canon}/archive/HEAD.zip"]
        if kind == "github"
        else [f"{canon}/-/archive/main/{slug.split('/')[-1]}-main.zip", f"{canon}/-/archive/master/{slug.split('/')[-1]}-master.zip"]
    )
    raw_bytes = None
    last_err = ""
    for zu in zip_urls:
        try:
            req = urllib.request.Request(zu, headers={"User-Agent": "rx2mar-audit"})
            with urllib.request.urlopen(req, timeout=25) as r:
                if r.status == 200:
                    # Cap download at 40 MB to avoid giant model weights
                    buf = io.BytesIO()
                    total = 0
                    while True:
                        chunk = r.read(65536)
                        if not chunk:
                            break
                        buf.write(chunk)
                        total += len(chunk)
                        if total > 45_000_000:
                            last_err = "zip_gt_45MB_truncated"
                            break
                    raw_bytes = buf.getvalue()
                    res["http_alive"] = True
                    break
        except Exception as e:
            last_err = str(e)[:120]

    if not raw_bytes or not res["http_alive"]:
        res["error"] = last_err or "download_failed"
        return res

    # Unpack code files & inspect
    safe_slug = re.sub(r"[^A-Za-z0-9_.\-]+", "_", slug)[:65]
    target = CLONE_DIR / f"{pmcid}__{safe_slug}"
    target.mkdir(parents=True, exist_ok=True)

    hits = {k: [] for k in TABLE_PATS}
    total_f = 0
    code_f = 0
    try:
        with zipfile.ZipFile(io.BytesIO(raw_bytes)) as zf:
            cmt = (zf.comment or b"").decode("utf-8", errors="ignore").strip()
            if re.fullmatch(r"[0-9a-f]{40}", cmt, re.I):
                res["commit_sha"] = cmt
            for info in zf.infolist():
                if info.is_dir():
                    continue
                total_f += 1
                rel_parts = Path(info.filename).parts
                rel = "/".join(rel_parts[1:]) if len(rel_parts) > 1 else info.filename
                ext = Path(rel).suffix.lower()
                if ext not in CODE_EXTS or info.file_size > 3_000_000:
                    continue
                code_f += 1
                data = zf.read(info)
                # Save code file locally for exact provenance & later replication!
                dest = target / rel
                dest.parent.mkdir(parents=True, exist_ok=True)
                try:
                    dest.write_bytes(data)
                except Exception:
                    pass
                txt = data.decode("utf-8", errors="ignore")
                is_doc_only = ext in {".md", ".txt"}
                for k, pat in TABLE_PATS.items():
                    if pat.search(txt):
                        hits[k].append(("DOC:" if is_doc_only else "") + rel)
    except Exception as e:
        res["error"] = f"zip_parse_err: {str(e)[:100]}"
        return res

    res["files_total"] = total_f
    res["code_files_scanned"] = code_f
    code_med_hits = []
    for k in ["prescriptions", "emar", "emar_detail", "inputevents", "pharmacy", "poe", "pyxis"]:
        for rel in hits[k]:
            if not rel.startswith("DOC:"):
                code_med_hits.append(f"{k}:{rel}")
    res["has_extraction_code"] = len(code_med_hits) > 0
    compact_hits = {k: len([x for x in v if not x.startswith("DOC:")]) for k, v in hits.items() if any(not x.startswith("DOC:") for x in v)}
    res["hits_json"] = json.dumps(compact_hits)
    res["matched_files_sample"] = " | ".join(code_med_hits[:10])
    return res


def main():
    t0 = time.time()
    df = pd.read_csv(OUT_DIR / "tierA_repo_audit_results.csv")
    print(f"[ZIP Repo Audit] Auditing all {len(df)} eligible studies (already XML-parsed)...", flush=True)

    out_rows = []
    for idx, row in df.iterrows():
        pmcid = str(row["pmcid"])
        urls = [u.strip() for u in str(row.get("author_urls", "") or "").split("|") if u.strip()]
        # Deduplicate canonical URLs
        seen = set()
        cand_urls = []
        for u in urls:
            kind, canon, _ = parse_repo_url(u)
            if kind in {"ignore", "infra"}:
                continue
            if canon not in seen:
                seen.add(canon)
                cand_urls.append(u)

        best = None
        for u in cand_urls[:4]:
            au = audit_repo_zip(pmcid, u)
            if best is None:
                best = au
            elif au["has_extraction_code"] and not best["has_extraction_code"]:
                best = au
            elif au["http_alive"] and not best["http_alive"]:
                best = au
            elif au["code_files_scanned"] > best["code_files_scanned"] and au["has_extraction_code"] == best["has_extraction_code"]:
                best = au

        if best is None:
            best = {
                "repo_kind": "none", "repo_url": "", "http_alive": False, "commit_sha": "",
                "files_total": 0, "code_files_scanned": 0, "has_extraction_code": False,
                "hits_json": "{}", "matched_files_sample": "", "error": "no_author_repo_only_infra"
            }

        rec = dict(row)
        rec.update(best)
        hits = json.loads(best["hits_json"])
        if rec.get("mimic3_only_flag", False):
            rec["attrition_tier"] = "EXCL_MIMIC3_ONLY_NO_EMAR"
        elif best["repo_kind"] in {"none", "infra", "ignore", "github_profile_only"}:
            rec["attrition_tier"] = "NR-1a_infra_only_or_no_author_repo"
        elif not best["http_alive"]:
            rec["attrition_tier"] = "NR-1b_dead_or_private_repo_404"
        elif not best["has_extraction_code"]:
            rec["attrition_tier"] = "NR-1c_model_or_stats_only_no_ehr_med_sql"
        elif hits.get("emar", 0) > 0 and (hits.get("event_txt", 0) > 0 or hits.get("not_given_filter", 0) > 0):
            rec["attrition_tier"] = "NR-3_already_uses_cleaned_emar"
        elif hits.get("cxr_or_notes", 0) > 0 and hits.get("prescriptions", 0) == 0 and hits.get("inputevents", 0) == 0:
            rec["attrition_tier"] = "NR-2_external_or_unloaded_modality"
        else:
            rec["attrition_tier"] = "Tier-A_candidate_for_replication"

        out_rows.append(rec)
        if best["repo_url"] or rec["attrition_tier"] == "Tier-A_candidate_for_replication":
            print(
                f"  [{idx+1:2d}/80] {pmcid} ({rec.get('pub_year','')}, {str(rec.get('journal',''))[:22]:22s}) "
                f"-> {rec['attrition_tier']:39s} | sha={str(best['commit_sha'])[:8]:8s} | {best['hits_json']} | {best['repo_url']}",
                flush=True
            )

    df_out = pd.DataFrame(out_rows)
    df_out.to_csv(OUT_DIR / "tierA_repo_audit_results.csv", index=False)

    print(f"\n=== COMPLETE 80-STUDY PRISMA REPO AUDIT ({time.time()-t0:.1f}s) ===")
    print(df_out["attrition_tier"].value_counts().to_string())

    for tier in ["Tier-A_candidate_for_replication", "NR-3_already_uses_cleaned_emar"]:
        sub = df_out[df_out["attrition_tier"] == tier]
        print(f"\n=== {tier} ({len(sub)} STUDIES) ===")
        for _, r in sub.iterrows():
            print(f"  * {r['pmcid']} ({r['pub_year']}) [{r['journal']}] | Drug: {r['drug_focus']} | Type: {r['study_type']} | M4v: {r['m4_versions_mentioned']} | NWICU={r['has_nwicu']}")
            print(f"    Title: {r['title']}")
            print(f"    Repo : {r['repo_url']} (SHA: {r['commit_sha']}) | Hits: {r['hits_json']}")
            print(f"    Files: {str(r['matched_files_sample'])[:220]}")


if __name__ == "__main__":
    main()
