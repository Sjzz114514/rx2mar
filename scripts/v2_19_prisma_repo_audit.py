"""
Pillar 5 (Step 2 & 3): Deterministic PRISMA-ScR Screening Prep + Unlimited Git Shallow-Clone Repo Audit
Zero GitHub REST API rate-limit issues (uses `git ls-remote` + `git clone --depth 1`!).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import urllib.request
from pathlib import Path
import pandas as pd

OUT_DIR = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/replication_v2"
CLONE_DIR = OUT_DIR / "cloned_repos"
CLONE_DIR.mkdir(parents=True, exist_ok=True)

CODE_EXTS = {".sql", ".py", ".r", ".ipynb", ".rmd", ".sh", ".yaml", ".yml", ".txt", ".md"}
TABLE_PATS = {
    "prescriptions": re.compile(r"\bprescriptions\b", re.I),
    "emar": re.compile(r"\bemar\b", re.I),
    "emar_detail": re.compile(r"\bemar_detail\b", re.I),
    "event_txt": re.compile(r"\bevent_txt\b", re.I),
    "not_given_filter": re.compile(r"not\s+given|sliding\s+scale|administered|hold\s+dose", re.I),
    "inputevents": re.compile(r"\binputevents\b", re.I),
    "pharmacy": re.compile(r"\bpharmacy\b", re.I),
    "poe": re.compile(r"\bpoe\b", re.I),
    "pyxis": re.compile(r"\bpyxis\b", re.I),
    "mimiciv_schema": re.compile(r"mimiciv_(?:hosp|icu|derived|ed)|mimic_(?:hosp|icu|core)|hosp[/\\.]prescriptions|hosp[/\\.]emar|icu[/\\.]inputevents", re.I),
    "nwicu_schema": re.compile(r"\bnwicu\b|nw_hosp|nw_icu", re.I),
    "mimic3_only": re.compile(r"mimiciii|mimic_iii|mimic-iii", re.I),
    "cxr_or_notes": re.compile(r"mimic-cxr|mimic_cxr|radiology|discharge\.csv|noteevents", re.I),
}


def normalize_git_url(url: str) -> tuple[str, str]:
    """Return (kind, canonical_url). kind in {'github', 'gitlab', 'zenodo', 'osf', 'other'}."""
    u = url.strip().rstrip("/")
    m = re.match(r"https?://(?:www\.)?github\.com/([A-Za-z0-9_.\-]+)/([A-Za-z0-9_.\-]+)", u, re.I)
    if m:
        owner, repo = m.group(1), m.group(2).removesuffix(".git")
        # Filter out generic GitHub pages like /topics/, /orgs/, /features/, /issues
        if owner.lower() in {"topics", "orgs", "features", "marketplace", "explore", "settings", "login", "sponsors"}:
            return "ignore", u
        return "github", f"https://github.com/{owner}/{repo}"
    m = re.match(r"https?://(?:www\.)?gitlab\.com/([A-Za-z0-9_.\-]+)/([A-Za-z0-9_.\-]+)", u, re.I)
    if m:
        return "gitlab", f"https://gitlab.com/{m.group(1)}/{m.group(2).removesuffix('.git')}"
    if "zenodo.org" in u.lower():
        return "zenodo", u
    if "osf.io" in u.lower():
        return "osf", u
    return "other", u


def audit_single_git_repo(pmcid: str, url: str) -> dict:
    kind, canon = normalize_git_url(url)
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
    if kind == "ignore":
        res["error"] = "non_repo_url"
        return res

    if kind in {"zenodo", "osf", "other"}:
        try:
            req = urllib.request.Request(canon, headers={"User-Agent": "rx2mar-audit"})
            with urllib.request.urlopen(req, timeout=15) as r:
                res["http_alive"] = (r.status == 200)
        except Exception as e:
            res["error"] = str(e)[:120]
        return res

    # git ls-remote (fast, no API rate limit, non-interactive so private repos fail cleanly!)
    env = dict(os.environ)
    env["GIT_TERMINAL_PROMPT"] = "0"
    try:
        p = subprocess.run(
            ["git", "ls-remote", canon, "HEAD"],
            capture_output=True, text=True, timeout=20, env=env
        )
        if p.returncode != 0 or not p.stdout.strip():
            res["error"] = (p.stderr.strip() or "unreachable_or_private")[:140]
            return res
        sha = p.stdout.strip().split()[0]
        res["http_alive"] = True
        res["commit_sha"] = sha
    except Exception as e:
        res["error"] = f"ls_remote_err: {str(e)[:100]}"
        return res

    # Shallow clone (skip huge binary blobs >2MB)
    slug = re.sub(r"[^A-Za-z0-9_.\-]+", "_", canon.replace("https://", ""))[:80]
    target = CLONE_DIR / f"{pmcid}__{slug}"
    if not target.exists():
        try:
            cp = subprocess.run(
                ["git", "clone", "--depth", "1", "--filter=blob:limit=2m", canon, str(target)],
                capture_output=True, text=True, timeout=60, env=env
            )
            if cp.returncode != 0:
                res["error"] = f"clone_err: {cp.stderr.strip()[:120]}"
                return res
        except Exception as e:
            res["error"] = f"clone_timeout: {str(e)[:100]}"
            return res

    # Scan all code files in cloned repo
    hits = {k: [] for k in TABLE_PATS}
    total_f = 0
    code_f = 0
    for fp in target.rglob("*"):
        if ".git" in fp.parts or not fp.is_file():
            continue
        total_f += 1
        ext = fp.suffix.lower()
        if ext not in CODE_EXTS or fp.stat().st_size > 2_500_000:
            continue
        code_f += 1
        try:
            txt = fp.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        rel = str(fp.relative_to(target)).replace("\\", "/")
        is_doc_only = ext in {".md", ".txt"}
        for k, pat in TABLE_PATS.items():
            if pat.search(txt):
                # Record code files separately from README/docs
                hits[k].append(("DOC:" if is_doc_only else "") + rel)

    res["files_total"] = total_f
    res["code_files_scanned"] = code_f
    # Real EHR medication extraction code = non-doc hit on prescriptions/emar/inputevents/pharmacy/poe/pyxis
    code_med_hits = []
    for k in ["prescriptions", "emar", "emar_detail", "inputevents", "pharmacy", "poe", "pyxis"]:
        for rel in hits[k]:
            if not rel.startswith("DOC:"):
                code_med_hits.append(f"{k}:{rel}")
    res["has_extraction_code"] = len(code_med_hits) > 0
    compact_hits = {k: len([x for x in v if not x.startswith("DOC:")]) for k, v in hits.items() if any(not x.startswith("DOC:") for x in v)}
    res["hits_json"] = json.dumps(compact_hits)
    res["matched_files_sample"] = " | ".join(code_med_hits[:8])
    return res


def run_repo_audit(eligible_csv: Path):
    df = pd.read_csv(eligible_csv)
    print(f"[Repo Audit] Auditing {len(df)} screened eligible studies...", flush=True)
    out_rows = []
    for idx, row in df.iterrows():
        pmcid = str(row["pmcid"])
        urls = [u.strip() for u in str(row.get("author_urls", "") or "").split("|") if u.strip()]
        best = None
        all_audits = []
        for u in urls[:4]:
            au = audit_single_git_repo(pmcid, u)
            all_audits.append(au)
            if best is None:
                best = au
            elif au["has_extraction_code"] and not best["has_extraction_code"]:
                best = au
            elif au["http_alive"] and not best["http_alive"]:
                best = au
        if best is None:
            best = {
                "repo_kind": "none", "repo_url": "", "http_alive": False, "commit_sha": "",
                "files_total": 0, "code_files_scanned": 0, "has_extraction_code": False,
                "hits_json": "{}", "matched_files_sample": "", "error": "no_author_url_only_infra"
            }
        rec = dict(row)
        rec.update(best)
        # Assign deterministic attrition code
        hits = json.loads(best["hits_json"])
        if not best["http_alive"]:
            rec["attrition_tier"] = "NR-1a_dead_or_no_author_repo"
        elif not best["has_extraction_code"]:
            rec["attrition_tier"] = "NR-1b_model_only_no_ehr_med_sql"
        elif hits.get("emar", 0) > 0 and (hits.get("event_txt", 0) > 0 or hits.get("not_given_filter", 0) > 0):
            rec["attrition_tier"] = "NR-3_already_uses_cleaned_emar"
        elif hits.get("cxr_or_notes", 0) > 0 and hits.get("prescriptions", 0) == 0 and hits.get("inputevents", 0) == 0:
            rec["attrition_tier"] = "NR-2_external_or_unloaded_modality"
        else:
            rec["attrition_tier"] = "Tier-A_candidate_for_replication"
        out_rows.append(rec)
        print(f"  [{idx+1}/{len(df)}] {pmcid} ({row.get('pub_year','')}, {row.get('journal','')[:22]}): {rec['attrition_tier']} | {best['hits_json']} | {best['repo_url']}", flush=True)

    df_out = pd.DataFrame(out_rows)
    df_out.to_csv(OUT_DIR / "tierA_repo_audit_results.csv", index=False)
    print("\n=== REPO AUDIT SUMMARY ===")
    print(df_out["attrition_tier"].value_counts().to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--audit-repos", type=str, default="")
    args = ap.parse_args()
    if args.audit_repos:
        run_repo_audit(Path(args.audit_repos))
