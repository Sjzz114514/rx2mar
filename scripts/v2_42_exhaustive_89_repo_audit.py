"""
Exhaustive Read-Only Repository Completeness Audit Across ALL 89 Eligible Studies (v2.4 prep).

Checks every blind spot identified in v2_19d / v2_19e:
  1. Expanded URL/DOI extraction across ALL 89 PMC JATS XMLs (GitHub, GitHub.io, GitLab, Bitbucket,
     Zenodo, OSF, Figshare, Code Ocean, Hugging Face, Dryad, Synapse, Dataverse, Mendeley, Gitee,
     Kaggle, SourceForge, Colab, Drive, Dropbox, PhysioNet, RPubs, plus DOIs 10.5281/10.6084/10.17605/
     10.5061/10.7910/10.17632/10.24433/10.13026, plus bare host/path strings without https://).
  2. Strict exact-match infra allowlist for MIT-LCP (catches study repos like MIT-LCP/three-pressor-problem).
  3. Extracts verbatim Data/Code Availability sections & keyword context windows.
  4. Re-scans ALL 14 NR-1c cloned repos with broadened EHR/derived/drug regexes (including .md/.txt/.qmd/.m/etc.)
     AND inspects ALL files/extensions across every NR-1c ZIP (not just scanned ones).
  5. Queries live non-GitHub APIs (OSF v2 nodes/registrations/files/children, Zenodo records, Figshare articles)
     and re-verifies all 3 NR-1b URLs + newly discovered repos.
  6. Never modifies any certified v1.1-v2.3 file, v2.1.2 code, or scorecard. Writes ONLY inside
     outputs/replication_v2/v24_repo_completeness_audit/.
"""
from __future__ import annotations
import os

import html
import io
import json
import re
import sys
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
REP_DIR = ROOT / "outputs" / "replication_v2"
CLONE_DIR = REP_DIR / "cloned_repos"
AUDIT_DIR = REP_DIR / "v24_repo_completeness_audit"
XML_DIR = AUDIT_DIR / "xml_89"
NEW_CLONE_DIR = AUDIT_DIR / "newly_inspected_repos"
AUDIT_DIR.mkdir(parents=True, exist_ok=True)
XML_DIR.mkdir(parents=True, exist_ok=True)
NEW_CLONE_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "rx2mar-v24-completeness-audit/1.0 (academic reproducibility audit)"}

# Exact-match official infrastructure slugs (NO blanket mit-lcp/* wildcard!)
EXACT_INFRA_SLUGS = {
    "mit-lcp/mimic-code", "mitlcp/mimic-code", "mit-lcp/mimiccode",
    "mit-lcp/mimic-iv", "mit-lcp/mimic-iii", "mit-lcp/mimic-iv-ed",
    "mit-lcp/mimic-omop", "mit-lcp/mimic-cxr", "mit-lcp/mimic-iv-note",
    "mit-lcp/mimic-iv-ecg", "mit-lcp/eicu-code", "mit-lcp/nwicu",
    "mit-lcp/nwicu-code", "mit-lcp/wfdb-python", "mit-lcp/mimic-website",
    "ohdsi/mimic", "eth-mds/ricu", "sunlabuiuc/pyhealth",
    "rvandewater/yaib", "rvandewater/yaib-cohorts",
    "medical-event-data-standard/meds", "kind-lab/meds",
    "common-longitudinal-icu-data-format/clif-mimic", "common-longitudinal-icu-data-format/clif",
    "huggingface/transformers", "pytorch/pytorch", "scikit-learn/scikit-learn",
    "dmlc/xgboost", "microsoft/lightgbm", "shap/shap", "slundberg/shap",
    "rstudio/reticulate", "rstudio/rstudio", "cran/tableone", "wesselb/neuralprocesses",
    "tidyverse/tidyverse", "benjaminrich/table1", "atlascumc/icd10-icd9-codes-conversion",
    "ningyile/bdmcc_app", "ningyile/bdmcc", "catboost/catboost", "tensorflow/tensorflow",
    "pandas-dev/pandas", "numpy/numpy", "scipy/scipy", "statsmodels/statsmodels",
    "tidymodels/tidymodels", "jstatsoft/jstatsoft", "r-lib/devtools",
}

# Explicitly tracked secondary coauthor dependencies (NOT generic infrastructure; audited separately)
SECONDARY_DEP_SLUGS = {
    "xuzhenxing2019/sepsis_subphenotype",
}

HOST_DOMAINS = (
    r"github\.com|[a-z0-9\-]+\.github\.io|gitlab\.[a-z0-9.\-]+|[a-z0-9\-]+\.gitlab\.io|bitbucket\.org|"
    r"zenodo\.org|osf\.io|[a-z0-9\-]*\.?figshare\.com|codeocean\.com|"
    r"huggingface\.co|datadryad\.org|synapse\.org|dataverse\.harvard\.edu|"
    r"data\.mendeley\.com|gitee\.com|kaggle\.com|sourceforge\.net|"
    r"colab\.research\.google\.com|drive\.google\.com|dropbox\.com|"
    r"rpubs\.com|pypi\.org|cran\.r-project\.org|physionet\.org|gist\.github\.com"
)

URL_RE = re.compile(
    rf"(?:https?://)?(?:www\.)?(?:{HOST_DOMAINS})/[A-Za-z0-9_.\-~/%+#?=]+",
    re.I,
)
DOI_REPO_RE = re.compile(
    r"(?:https?://(?:dx\.)?doi\.org/|doi:\s*)?(?:10\.5281|10\.6084|10\.17605|10\.5061|10\.7910|10\.17632|10\.24433|10\.13026)/[A-Za-z0-9_.\-/]+",
    re.I,
)
KW_RE = re.compile(
    r"github|gitlab|bitbucket|zenodo|osf\.io|\bosf\b|figshare|code\s*ocean|codeocean|"
    r"hugging\s*face|huggingface|dryad|synapse\.org|dataverse|mendeley|gitee|kaggle|"
    r"code\s+availab|source\s+code|analysis\s+code|supplementary\s+code|custom\s+code|"
    r"github\s+repository|code\s+repository|three-pressor",
    re.I,
)

BROAD_EHR_PATS = {
    "prescriptions": re.compile(r"prescri(?:ption|bing)", re.I),
    "emar": re.compile(r"\bemar\b|emar_detail", re.I),
    "event_txt": re.compile(r"\bevent_txt\b", re.I),
    "inputevents": re.compile(r"inputevent", re.I),
    "pharmacy": re.compile(r"\bpharmacy\b", re.I),
    "poe": re.compile(r"\bpoe(?:_detail)?\b", re.I),
    "pyxis": re.compile(r"\bpyxis\b", re.I),
    "derived_tbl": re.compile(
        r"mimiciv_derived|mimic_derived|vasoactive_agent|norepinephrine_equivalent|"
        r"\bantibiotic\b|\bnorepinephrine\b|\bepinephrine\b|\bphenylephrine\b|"
        r"\bvasopressin\b|\bdopamine\b|\bdobutamine\b|\bmilrinone\b|first_day_",
        re.I,
    ),
    "mimic_schema": re.compile(r"mimiciv_(?:hosp|icu|derived|ed|note|ecg)|mimic_(?:hosp|icu|core|derived)|physionet-data", re.I),
    "nwicu": re.compile(r"\bnwicu\b|nw_hosp|nw_icu|northwestern", re.I),
    "itemid_or_ditems": re.compile(r"\bitemid\b|\bd_items\b|\bd_labitems\b|\brxnorm\b|\bndc\b|\bgsn\b", re.I),
    "sql_select": re.compile(r"\bSELECT\b.{0,120}\bFROM\b", re.I | re.S),
    "file_load": re.compile(r"read_csv|read\.csv|read_parquet|read_feather|read_pickle|read_excel|read_sql|pd\.load|pickle\.load", re.I),
    "drug_names": re.compile(
        r"\bvancomycin\b|\benoxaparin\b|\bcorticosteroid\b|\bdexamethasone\b|\bhydrocortisone\b|"
        r"\bmethylprednisolone\b|\bprednisone\b|\bdexmedetomidine\b|\balbumin\b|\bcrystalloid\b|"
        r"\bcitrate\b|\bfurosemide\b|\bheparin\b|\binsulin\b|\bbeta.?blocker\b|\bmetoprolol\b|"
        r"\bfentanyl\b|\bmorphine\b|\bpropofol\b|\bmidazolam\b|\bketamine\b|\bantibiotics?\b",
        re.I,
    ),
    "not_given": re.compile(r"not\s+given|sliding\s+scale|hold\s+dose|administered", re.I),
}

TEXT_EXTS = {
    ".sql", ".py", ".r", ".ipynb", ".rmd", ".qmd", ".sh", ".bash", ".ps1",
    ".yaml", ".yml", ".json", ".toml", ".cfg", ".ini", ".txt", ".md", ".rst",
    ".jl", ".do", ".sas", ".m", ".stan", ".bugs", ".cpp", ".c", ".h", ".java",
    ".js", ".ts", ".rs", ".go", ".pl", ".rb", ".tex", ".dockerfile",
}


def http_get_json(url: str, timeout: int = 20):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.status, json.loads(r.read().decode("utf-8", errors="replace"))


def http_check(url: str, timeout: int = 15):
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.geturl(), ""
    except urllib.error.HTTPError as e:
        return e.code, url, f"HTTP {e.code}"
    except Exception as e:
        return -1, url, str(e)[:120]


def fetch_missing_xmls(pmcids: list[str]) -> None:
    missing = [p for p in pmcids if not (XML_DIR / f"{p}.xml").exists()]
    if not missing:
        print(f"[XML] All {len(pmcids)} XMLs already cached.", flush=True)
        return
    print(f"[XML] Fetching {len(missing)}/{len(pmcids)} PMC JATS XMLs...", flush=True)
    for s in range(0, len(missing), 6):
        batch = missing[s:s+6]
        nums = [p.replace("PMC", "") for p in batch]
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={','.join(nums)}&retmode=xml"
        for attempt in range(4):
            try:
                req = urllib.request.Request(url, headers=HEADERS)
                raw = urllib.request.urlopen(req, timeout=45).read().decode("utf-8", errors="replace")
                arts = re.findall(r"<article\b.*?</article>", raw, re.S)
                saved = 0
                for art in arts:
                    m = re.search(
                        r'<article-id[^>]*pub-id-type=["\'](?:pmcid|pmc|pmc-uid)["\'][^>]*>(?:PMC)?(\d+)</article-id>',
                        art, re.I,
                    )
                    if m:
                        pid = f"PMC{m.group(1)}"
                        (XML_DIR / f"{pid}.xml").write_text(art, encoding="utf-8")
                        saved += 1
                print(f"  batch {s+1}-{min(s+6, len(missing))}: fetched {saved}/{len(batch)}", flush=True)
                break
            except Exception as e:
                print(f"  WARN batch {s+1} attempt {attempt+1}: {e}", flush=True)
                time.sleep(2.0 * (attempt + 1))
        time.sleep(0.45)

    still = [p for p in pmcids if not (XML_DIR / f"{p}.xml").exists()]
    if still:
        print(f"[XML] Retrying {len(still)} single PMCIDs...", flush=True)
        for p in still:
            num = p.replace("PMC", "")
            url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={num}&retmode=xml"
            try:
                req = urllib.request.Request(url, headers=HEADERS)
                raw = urllib.request.urlopen(req, timeout=45).read().decode("utf-8", errors="replace")
                if "<article" in raw:
                    (XML_DIR / f"{p}.xml").write_text(raw, encoding="utf-8")
                    print(f"  single {p}: OK", flush=True)
            except Exception as e:
                print(f"  single {p}: FAIL {e}", flush=True)
            time.sleep(0.5)


def clean_url(u: str) -> str:
    u = html.unescape(u.strip())
    # Normalize duplicate path slashes (e.g. https://github.com//user/repo) while keeping scheme://
    u = re.sub(r"(?<!:)/{2,}", "/", u)
    u = u.rstrip(".,;:)]}<>'\"\\")
    while u.endswith(")") and u.count(")") > u.count("("):
        u = u[:-1]
    return u


def classify_url(u: str) -> tuple[str, str]:
    low = u.lower()
    m = re.search(r"github\.com/([A-Za-z0-9_.\-]+)/([A-Za-z0-9_.\-]+)", u, re.I)
    if m and "gist.github.com" not in low:
        owner, repo = m.group(1), m.group(2).removesuffix(".git")
        slug = f"{owner}/{repo}".lower()
        if owner.lower() in {"topics", "orgs", "features", "marketplace", "explore", "settings", "login", "sponsors", "about"}:
            return "ignore", slug
        if slug in EXACT_INFRA_SLUGS:
            return "infra", slug
        if slug in SECONDARY_DEP_SLUGS:
            return "secondary_coauthor_dependency", slug
        if owner.lower() in {"mit-lcp", "mitlcp"}:
            return "MIT_LCP_NON_INFRA_STUDY", slug
        return "github_author_or_cited", slug
    if "github.com" in low and "gist.github.com" not in low:
        return "github_profile_or_root", low
    if "gist.github.com" in low:
        return "gist", u
    if "github.io" in low:
        return "github_io", u
    if "gitlab." in low or "gitlab.io" in low:
        return "gitlab", u
    if "bitbucket.org" in low:
        return "bitbucket", u
    if "zenodo.org" in low or "10.5281/" in low:
        return "zenodo", u
    if "osf.io" in low or "10.17605/" in low:
        return "osf", u
    if "figshare.com" in low or "10.6084/" in low:
        return "figshare", u
    if "codeocean.com" in low or "10.24433/" in low:
        return "codeocean", u
    if "huggingface.co" in low:
        return "huggingface", u
    if "datadryad.org" in low or "10.5061/" in low:
        return "dryad", u
    if "synapse.org" in low:
        return "synapse", u
    if "dataverse" in low or "10.7910/" in low:
        return "dataverse", u
    if "mendeley" in low or "10.17632/" in low:
        return "mendeley", u
    if "physionet.org" in low or "10.13026/" in low:
        return "physionet", u
    if "cran.r-project.org" in low or "pypi.org" in low:
        return "pkg_index", u
    if "gitee.com" in low:
        return "gitee", u
    if "kaggle.com" in low:
        return "kaggle", u
    if "colab.research.google.com" in low:
        return "colab", u
    if "drive.google.com" in low or "dropbox.com" in low:
        return "cloud_drive", u
    if "rpubs.com" in low or "sourceforge.net" in low:
        return "other_host", u
    return "other", u


def parse_xml_for_paper(pmcid: str) -> dict:
    p = XML_DIR / f"{pmcid}.xml"
    if not p.exists():
        return {"xml_ok": False, "all_urls": [], "non_infra_urls": [], "non_gh_urls": [], "mit_lcp_non_infra": [], "avail_text": "", "kw_snippets": [], "xml_bytes": 0, "has_body": False}
    art = p.read_text(encoding="utf-8", errors="replace")
    # Check whether PMC only returned abstract/stub (no <body>)
    has_body = "<body" in art.lower()

    # Collect href attributes + ext-link text + uri text + stripped text
    hrefs = re.findall(r'xlink:href=["\']([^"\']+)["\']', art, re.I)
    uris = re.findall(r'<(?:ext-link|uri)\b[^>]*>(.*?)</(?:ext-link|uri)>', art, re.S | re.I)
    uris_clean = [re.sub(r"<[^>]+>", "", u) for u in uris]
    plain = html.unescape(re.sub(r"<[^>]+>", " ", art))
    plain_nospace = re.sub(r"\s+", " ", plain)
    # Also remove soft hyphens / zero-width chars
    plain_nospace = re.sub(r"[\u00ad\u200b\u200c\u200d\ufeff]", "", plain_nospace)

    # Also locate URLs inside <back>/<ref-list> vs body/front/notes
    body_and_notes = re.sub(r"<ref-list\b.*?</ref-list>", " [REF_LIST_REMOVED] ", art, flags=re.S | re.I)
    body_hrefs = set(clean_url(h) for h in re.findall(r'xlink:href=["\']([^"\']+)["\']', body_and_notes, re.I))
    body_plain = html.unescape(re.sub(r"<[^>]+>", " ", body_and_notes))
    body_plain = re.sub(r"[\u00ad\u200b\u200c\u200d\ufeff]", "", re.sub(r"\s+", " ", body_plain))

    raw_found = set()
    for src in hrefs + uris_clean + [plain_nospace]:
        for m in URL_RE.finditer(src):
            raw_found.add(clean_url(m.group(0)))
        for m in DOI_REPO_RE.finditer(src):
            raw_found.add(clean_url(m.group(0)))

    # Also keep ALL hrefs pointing to non-standard domains (e.g. supplementary files, institutional sites)
    extra_code_hrefs = []
    for h in hrefs:
        hc = clean_url(h)
        if any(k in hc.lower() for k in ("supplementary", "supplement", "static-content", "code", "script", ".zip", ".tar", ".gz", ".sql", ".py", ".r", "osf", "zenodo", "figshare", "bitbucket", "gitlab", "github", "codeocean", "hugging", "dryad", "synapse", "dataverse", "mendeley", "gitee", "kaggle")):
            extra_code_hrefs.append(hc)

    # Deduplicate by canonicalized key
    all_urls = []
    seen_keys = set()
    for u in sorted(raw_found):
        kind, key = classify_url(u)
        dedup = (kind, key.lower())
        if dedup in seen_keys:
            continue
        seen_keys.add(dedup)
        in_body = (u in body_hrefs) or (u.lower() in body_plain.lower()) or (key.lower() in body_plain.lower())
        all_urls.append({"url": u, "kind": kind, "key": key, "in_body_not_ref": in_body})

    # Extract Data/Code Availability sections & notes
    avail_parts = []
    for pat in [
        r'<sec[^>]*sec-type=["\'][^"\']*(?:data|code|avail|supp)[^"\']*["\'][^>]*>.*?</sec>',
        r'<notes[^>]*notes-type=["\'][^"\']*(?:data|code|avail)[^"\']*["\'][^>]*>.*?</notes>',
        r'<sec\b[^>]*>\s*<title[^>]*>[^<]*(?:data|code|software|availab|reproduc|supplement|material)[^<]*</title>.*?</sec>',
    ]:
        for m in re.finditer(pat, art, re.S | re.I):
            txt = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", m.group(0)))).strip()
            if txt and txt not in avail_parts:
                avail_parts.append(txt[:900])

    # Extract keyword snippets from body_and_notes (and count in ref-list)
    kw_snippets = []
    for m in KW_RE.finditer(body_plain):
        st = max(0, m.start() - 90)
        en = min(len(body_plain), m.end() + 140)
        snip = body_plain[st:en].strip()
        kw_snippets.append(snip)
        if len(kw_snippets) >= 10:
            break
    # If none in body, check full plain
    ref_kw_snippets = []
    if not kw_snippets:
        for m in KW_RE.finditer(plain_nospace):
            st = max(0, m.start() - 90)
            en = min(len(plain_nospace), m.end() + 140)
            ref_kw_snippets.append(plain_nospace[st:en].strip())
            if len(ref_kw_snippets) >= 6:
                break

    non_infra = [x for x in all_urls if x["kind"] not in {"infra", "ignore", "physionet", "pkg_index"}]
    non_gh = [x for x in non_infra if x["kind"] not in {"github_author_or_cited", "github_profile_or_root", "MIT_LCP_NON_INFRA_STUDY", "secondary_coauthor_dependency"}]
    mit_non_infra = [x for x in all_urls if x["kind"] == "MIT_LCP_NON_INFRA_STUDY"]

    # Check if PMC XML carries Open Access / license notice explaining missing body
    return {
        "xml_ok": True,
        "xml_bytes": int(p.stat().st_size),
        "xml_chars": len(art),
        "has_body": has_body,
        "all_urls": all_urls,
        "non_infra_urls": non_infra,
        "non_gh_urls": non_gh,
        "mit_lcp_non_infra": mit_non_infra,
        "extra_code_hrefs": sorted(set(extra_code_hrefs)),
        "avail_text": " || ".join(avail_parts[:4]),
        "kw_snippets": kw_snippets,
        "ref_kw_snippets": ref_kw_snippets,
    }


def deep_scan_dir(repo_dir: Path) -> dict:
    hits = {k: [] for k in BROAD_EHR_PATS}
    all_files = []
    for f in sorted(repo_dir.rglob("*")):
        if not f.is_file():
            continue
        rel = str(f.relative_to(repo_dir))
        ext = f.suffix.lower()
        all_files.append((rel, ext, f.stat().st_size))
        if ext in TEXT_EXTS or f.name.lower() in {"dockerfile", "makefile", "readme", "license"}:
            if f.stat().st_size > 10_000_000:
                continue
            txt = f.read_bytes().decode("utf-8", errors="ignore")
            for k, pat in BROAD_EHR_PATS.items():
                if pat.search(txt):
                    hits[k].append(rel)
    compact = {k: len(v) for k, v in hits.items() if v}
    samples = {k: v[:5] for k, v in hits.items() if v}
    return {
        "n_local_files": len(all_files),
        "hits_counts": compact,
        "hits_samples": samples,
    }


def list_github_zip_all_files(canon_url: str, save_dir: Path | None = None) -> dict:
    zu = f"{canon_url.rstrip('/')}/archive/HEAD.zip"
    try:
        req = urllib.request.Request(zu, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=30) as r:
            buf = io.BytesIO()
            total = 0
            truncated = False
            while True:
                chunk = r.read(65536)
                if not chunk:
                    break
                buf.write(chunk)
                total += len(chunk)
                if total > 80_000_000:
                    truncated = True
                    break
            raw = buf.getvalue()
        if truncated:
            return {"ok": False, "error": f"truncated>{total}", "files": [], "sha": ""}
        with zipfile.ZipFile(io.BytesIO(raw)) as zf:
            sha = (zf.comment or b"").decode("utf-8", errors="ignore").strip()
            files = []
            for info in zf.infolist():
                if info.is_dir():
                    continue
                parts = Path(info.filename).parts
                rel = "/".join(parts[1:]) if len(parts) > 1 else info.filename
                files.append({"rel": rel, "ext": Path(rel).suffix.lower(), "size": info.file_size})
                if save_dir is not None and (Path(rel).suffix.lower() in TEXT_EXTS or Path(rel).name.lower() in {"readme", "makefile", "dockerfile"}) and info.file_size <= 5_000_000:
                    dest = save_dir / rel
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    try:
                        dest.write_bytes(zf.read(info))
                    except Exception:
                        pass
            return {"ok": True, "error": "", "files": files, "sha": sha, "zip_bytes": total}
    except Exception as e:
        return {"ok": False, "error": str(e)[:150], "files": [], "sha": ""}


def inspect_osf_id(osf_id: str) -> dict:
    out = {"osf_id": osf_id, "kind": None, "title": "", "description": "", "files": [], "children": [], "wikis": [], "errors": []}
    for endpoint in ("nodes", "registrations", "preprints"):
        try:
            st, js = http_get_json(f"https://api.osf.io/v2/{endpoint}/{osf_id}/")
            if st == 200 and "data" in js:
                out["kind"] = endpoint
                attrs = js["data"].get("attributes", {})
                out["title"] = attrs.get("title", "")
                out["description"] = (attrs.get("description") or "")[:600]
                out["public"] = attrs.get("public")
                out["date_created"] = attrs.get("date_created")
                out["date_modified"] = attrs.get("date_modified")
                out["category"] = attrs.get("category")
                # Files (recursively walk osfstorage & github addon if linked)
                def walk_files(furl, depth=0):
                    if depth > 4:
                        return
                    try:
                        _, fj = http_get_json(furl)
                        for item in fj.get("data", []):
                            a = item.get("attributes", {})
                            out["files"].append({
                                "kind": a.get("kind"),
                                "name": a.get("name"),
                                "provider": a.get("provider"),
                                "path": a.get("materialized_path"),
                                "size": a.get("size"),
                                "download": item.get("links", {}).get("download"),
                            })
                            if a.get("kind") == "folder":
                                rel_url = item.get("relationships", {}).get("files", {}).get("links", {}).get("related", {}).get("href")
                                if rel_url:
                                    walk_files(rel_url, depth + 1)
                    except Exception as e:
                        out["errors"].append(f"files({furl}): {e}")
                walk_files(f"https://api.osf.io/v2/{endpoint}/{osf_id}/files/")
                # Children
                try:
                    _, cj = http_get_json(f"https://api.osf.io/v2/{endpoint}/{osf_id}/children/")
                    for ch in cj.get("data", []):
                        out["children"].append({"id": ch.get("id"), "title": ch.get("attributes", {}).get("title")})
                except Exception:
                    pass
                # Wikis
                try:
                    _, wj = http_get_json(f"https://api.osf.io/v2/{endpoint}/{osf_id}/wikis/")
                    for w in wj.get("data", []):
                        out["wikis"].append({"name": w.get("attributes", {}).get("name"), "download": w.get("links", {}).get("download")})
                except Exception:
                    pass
                break
        except Exception as e:
            out["errors"].append(f"{endpoint}: {e}")
    return out


def inspect_zenodo_id(rec_id: str) -> dict:
    out = {"zenodo_id": rec_id, "ok": False, "title": "", "files": [], "related": [], "error": ""}
    try:
        st, js = http_get_json(f"https://zenodo.org/api/records/{rec_id}")
        out["ok"] = (st == 200)
        md = js.get("metadata", {})
        out["title"] = md.get("title", "")
        out["resource_type"] = md.get("resource_type", {})
        out["related"] = md.get("related_identifiers", [])[:10]
        for f in js.get("files", []):
            out["files"].append({"key": f.get("key"), "size": f.get("size")})
    except Exception as e:
        out["error"] = str(e)[:150]
    return out


def inspect_figshare_url(url: str) -> dict:
    out = {"url": url, "ok": False, "title": "", "files": [], "error": ""}
    m = re.search(r"10\.6084/m9\.figshare\.(\d+)|figshare\.com/articles/[^/]+/[^/]+/(\d+)|figshare\.com/s/([A-Za-z0-9]+)", url, re.I)
    if not m:
        out["error"] = "no_id_matched"
        return out
    aid = m.group(1) or m.group(2)
    if aid:
        try:
            st, js = http_get_json(f"https://api.figshare.com/v2/articles/{aid}")
            out["ok"] = (st == 200)
            out["title"] = js.get("title", "")
            for f in js.get("files", []):
                out["files"].append({"name": f.get("name"), "size": f.get("size")})
        except Exception as e:
            out["error"] = str(e)[:150]
    else:
        out["error"] = f"private_link_{m.group(3)}"
    return out


def main():
    offline_only = "--offline-refresh" in sys.argv[1:]
    df = pd.read_csv(REP_DIR / "prisma_1142_complete_master_ledger.csv")
    elig = df[df["eligible"] == True].copy().reset_index(drop=True)
    print(f"=== Loaded {len(elig)} eligible studies (offline_only={offline_only}) ===", flush=True)

    pmcids = elig["pmcid"].astype(str).tolist()
    if not offline_only:
        fetch_missing_xmls(pmcids)

    parsed_map = {}
    rows_summary = []
    no_body_pmcids = []
    non_gh_hits = []
    mit_non_infra_hits = []

    for _, r in elig.iterrows():
        pmcid = str(r["pmcid"])
        tier = str(r["final_prisma_disposition"])
        post = str(r["post_execution_final_disposition"])
        info = parse_xml_for_paper(pmcid)
        parsed_map[pmcid] = info
        if not info["has_body"]:
            no_body_pmcids.append((pmcid, tier, info["xml_bytes"]))
        for x in info["non_gh_urls"]:
            non_gh_hits.append({"pmcid": pmcid, "tier": tier, **x})
        for x in info["mit_lcp_non_infra"]:
            mit_non_infra_hits.append({"pmcid": pmcid, "tier": tier, **x})
        rows_summary.append({
            "pmcid": pmcid,
            "pub_year": r["pub_year"],
            "journal": r["journal"],
            "tier": tier,
            "post_tier": post,
            "old_repo_url": r["repo_url"],
            "xml_ok": info["xml_ok"],
            "xml_bytes": info["xml_bytes"],
            "xml_chars": info.get("xml_chars", info["xml_bytes"]),
            "has_body": info["has_body"],
            "n_non_infra_urls": len(info["non_infra_urls"]),
            "n_non_infra_in_body": sum(1 for x in info["non_infra_urls"] if x["in_body_not_ref"]),
            "non_infra_urls_json": json.dumps(info["non_infra_urls"], ensure_ascii=False),
            "extra_code_hrefs_json": json.dumps(info.get("extra_code_hrefs", []), ensure_ascii=False),
            "mit_lcp_non_infra": " | ".join(x["url"] for x in info["mit_lcp_non_infra"]),
            "non_gh_urls": " | ".join(f"{x['kind']}:{x['url']}(body={x['in_body_not_ref']})" for x in info["non_gh_urls"]),
            "avail_text": info["avail_text"],
            "kw_snippets_json": json.dumps(info["kw_snippets"] or info["ref_kw_snippets"], ensure_ascii=False),
        })

    sum_df = pd.DataFrame(rows_summary)
    sum_df.to_csv(AUDIT_DIR / "all89_xml_url_extraction.csv", index=False)

    print(f"\n=== 1. XML BODY CHECK: {89 - len(no_body_pmcids)}/89 have <body>; {len(no_body_pmcids)} WITHOUT <body> ===", flush=True)
    for x in no_body_pmcids:
        print("  NO BODY:", x, flush=True)

    print(f"\n=== 2. MIT-LCP NON-INFRA REPOS ({len(mit_non_infra_hits)}) ===", flush=True)
    for x in mit_non_infra_hits:
        print("  ", x, flush=True)

    print(f"\n=== 3. ALL NON-GITHUB CODE/DATA URLs ({len(non_gh_hits)}) ===", flush=True)
    for x in non_gh_hits:
        print(f"  {x['pmcid']} ({x['tier']}) | {x['kind']:12s} | body={x['in_body_not_ref']} | {x['url']}", flush=True)

    print("\n=== 4. NR-1a PAPERS WITH ANY NON-INFRA URL OR NO-BODY ===", flush=True)
    for _, r in sum_df[sum_df["tier"] == "NR-1a_infra_only_or_no_author_repo"].iterrows():
        if r["n_non_infra_urls"] > 0 or not r["has_body"]:
            urls = [f"{x['kind']}:{x['url']}(body={x['in_body_not_ref']})" for x in json.loads(r["non_infra_urls_json"])]
            print(f"  {r['pmcid']} ({r['pub_year']} {r['journal']}) | body={r['has_body']} | urls={urls}", flush=True)

    # Also check NR-1a with NO github/infra URLs at all (why did they match query?)
    print("\n=== 5. NR-1a PAPERS WITH ZERO URLs AT ALL (checking keyword snippets) ===", flush=True)
    for _, r in sum_df[sum_df["tier"] == "NR-1a_infra_only_or_no_author_repo"].iterrows():
        info = parsed_map[r["pmcid"]]
        if len(info["all_urls"]) == 0:
            snips = (info["kw_snippets"] or info["ref_kw_snippets"])[:2]
            print(f"  {r['pmcid']} ({r['pub_year']} {r['journal']}) | body={r['has_body']} | snips={snips}", flush=True)

    prev_api_path = AUDIT_DIR / "api_and_nr1c_details.json"
    if offline_only and prev_api_path.exists():
        prev_api = json.loads(prev_api_path.read_text(encoding="utf-8"))
        api_results = prev_api["api_results"]
        nr1c_report = prev_api["nr1c_report"]
        print("\n=== [offline-refresh] Reusing persisted api_results & nr1c_report ===", flush=True)
    else:
        print("\n=== 6. NR-1b (3 papers) LIVE RE-CHECK & ALL XML URLs ===", flush=True)
        for _, r in sum_df[sum_df["tier"] == "NR-1b_dead_or_private_repo_404"].iterrows():
            st, final_u, err = http_check(str(r["old_repo_url"]))
            urls = json.loads(r["non_infra_urls_json"])
            print(f"  {r['pmcid']} | old={r['old_repo_url']} -> HTTP {st} ({err}) | all_non_infra={urls}", flush=True)
            print(f"    avail: {r['avail_text'][:300]}", flush=True)

        # Inspect MIT-LCP non-infra + all newly found non-GitHub URLs via live APIs
        print("\n=== 7. LIVE API INSPECTION OF NON-GITHUB & MIT-LCP STUDY REPOS ===", flush=True)
        api_results = {}
        for x in mit_non_infra_hits:
            slug = x["key"]
            canon = f"https://github.com/{slug}"
            sd = NEW_CLONE_DIR / f"{x['pmcid']}__{slug.replace('/', '_')}"
            sd.mkdir(parents=True, exist_ok=True)
            zr = list_github_zip_all_files(canon, save_dir=sd)
            ds = deep_scan_dir(sd) if zr["ok"] else {}
            api_results[canon] = {"zip": {k: v for k, v in zr.items() if k != "files"}, "n_files": len(zr["files"]), "files": zr["files"][:40], "scan": ds}
            print(f"  [GH] {canon}: ok={zr['ok']} sha={zr['sha'][:12]} files={len(zr['files'])} hits={ds.get('hits_counts')}", flush=True)

        seen_ng = set()
        for x in non_gh_hits:
            u = x["url"]
            kind = x["kind"]
            if u in seen_ng:
                continue
            seen_ng.add(u)
            if kind == "osf":
                m = re.search(r"osf\.io/(?:registries/(?:osf/)?)?([a-z0-9]{5})\b|10\.17605/OSF\.IO/([a-z0-9]{5})\b", u, re.I)
                if m:
                    oid = (m.group(1) or m.group(2)).lower()
                    res = inspect_osf_id(oid)
                    api_results[u] = res
                    print(f"  [OSF] {x['pmcid']} {u} -> kind={res['kind']} title={res['title']!r} files={len(res['files'])} children={len(res['children'])} wikis={len(res['wikis'])}", flush=True)
            elif kind == "zenodo":
                m = re.search(r"zenodo\.org/(?:records?|doi)/?(?:10\.5281/zenodo\.)?(\d+)|10\.5281/zenodo\.(\d+)", u, re.I)
                if m:
                    zid = m.group(1) or m.group(2)
                    res = inspect_zenodo_id(zid)
                    api_results[u] = res
                    print(f"  [ZENODO] {x['pmcid']} {u} -> ok={res['ok']} title={res['title']!r} files={res['files'][:8]}", flush=True)
            elif kind == "figshare":
                res = inspect_figshare_url(u)
                api_results[u] = res
                print(f"  [FIGSHARE] {x['pmcid']} {u} -> ok={res['ok']} title={res['title']!r} files={res['files'][:8]} err={res['error']}", flush=True)
            elif kind in {"gitlab", "bitbucket", "codeocean", "huggingface", "dryad", "synapse", "dataverse", "mendeley", "gitee", "kaggle", "github_io"}:
                full_u = u if u.startswith("http") else "https://" + u
                st, fu, err = http_check(full_u)
                api_results[u] = {"http_status": st, "final_url": fu, "error": err}
                print(f"  [{kind.upper()}] {x['pmcid']} {full_u} -> HTTP {st} ({err})", flush=True)
            time.sleep(0.25)

        # Also check ALL 14 NR-1c repos (broad scan on cloned_repos + list ALL skipped extensions from GitHub ZIP!)
        print("\n=== 8. DEEP SCAN OF ALL 14 NR-1c REPOS + SKIPPED FILE EXTENSIONS ===", flush=True)
        nr1c_report = []
        for _, r in sum_df[sum_df["tier"] == "NR-1c_model_or_stats_only_no_ehr_med_sql"].iterrows():
            pmcid = r["pmcid"]
            old_u = str(r["old_repo_url"])
            info = parsed_map[pmcid]
            body_non_infra = [x for x in info["non_infra_urls"] if x["in_body_not_ref"]]
            # Check all local cloned dirs for this pmcid
            local_dirs = sorted(d for d in CLONE_DIR.iterdir() if d.is_dir() and d.name.startswith(pmcid + "__"))
            dir_scans = {}
            for ld in local_dirs:
                dir_scans[ld.name] = deep_scan_dir(ld)
            skipped_exts = {}
            zip_meta = {"attempted": False, "limit_bytes": 80_000_000}
            if "github.com/" in old_u:
                zr = list_github_zip_all_files(old_u)
                zip_meta = {
                    "attempted": True,
                    "url": f"{old_u.rstrip('/')}/archive/HEAD.zip",
                    "limit_bytes": 80_000_000,
                    "ok": bool(zr["ok"]),
                    "zip_bytes": int(zr.get("zip_bytes", 0)),
                    "sha": zr.get("sha", ""),
                    "n_files": len(zr["files"]),
                    "truncated": zr.get("error", "").startswith("truncated>"),
                    "error": zr.get("error", ""),
                }
                if zr["ok"]:
                    from collections import Counter
                    old_exts = {".sql", ".py", ".r", ".ipynb", ".rmd", ".sh", ".yaml", ".yml", ".txt", ".md", ".jl", ".do", ".sas"}
                    skipped = [f for f in zr["files"] if f["ext"] not in old_exts or f["size"] > 3_000_000]
                    skipped_exts = dict(Counter(f["ext"] or "<noext>" for f in skipped))
                    skipped_big = [f["rel"] for f in skipped if f["ext"] in old_exts]
                else:
                    skipped_big = [zr["error"]]
            else:
                skipped_big = []
            nr1c_rec = {
                "pmcid": pmcid,
                "old_repo_url": old_u,
                "n_body_non_infra": len(body_non_infra),
                "body_non_infra": [f"{x['kind']}:{x['url']}" for x in body_non_infra],
                "local_dir_scans": dir_scans,
                "zip_meta": zip_meta,
                "skipped_exts": skipped_exts,
                "skipped_big_code": skipped_big,
                "avail_text": info["avail_text"][:500],
            }
            nr1c_report.append(nr1c_rec)
            print(f"  {pmcid} | old={old_u} | body_urls={len(body_non_infra)} | skipped_exts={skipped_exts}", flush=True)
            for dn, ds in dir_scans.items():
                if ds["hits_counts"]:
                    print(f"    dir={dn}: {ds['hits_counts']}", flush=True)
                else:
                    print(f"    dir={dn}: {{}} (n={ds['n_local_files']})", flush=True)


    # Check if ANY of the 89 papers has a GitHub URL (body OR ref-list) not in cloned_repos or newly_inspected_repos
    # Exact canonical provenance: (1) full exact dir name in cloned_repos/newly_inspected_repos, OR
    # (2) exact (pmcid, repo_url) recorded as http_alive in legacy repo audit CSVs paired with exact v2_19e 65-char slug target on disk (no arbitrary prefix matching).
    print("\n=== 9. CHECK ANY GITHUB URL (BODY OR REF) NOT IN cloned_repos/newly_inspected_repos ===", flush=True)
    cloned_names = {d.name.lower() for d in CLONE_DIR.iterdir() if d.is_dir()}
    new_cloned_names = {d.name.lower() for d in NEW_CLONE_DIR.iterdir() if d.is_dir()} if NEW_CLONE_DIR.exists() else set()
    all_exact_names = cloned_names | new_cloned_names
    verified_legacy_pairs = {}
    for csv_name in ["prisma_80_repo_audit_final.csv", "delta_eligible_repo_audit.csv"]:
        cp = REP_DIR / csv_name
        if not cp.exists():
            continue
        adf = pd.read_csv(cp)
        for _, ar in adf.iterrows():
            ru = str(ar.get("repo_url", "") or "").strip()
            alive = ar.get("http_alive", False)
            if alive in (True, "True", "true", 1, "1") and "github.com/" in ru.lower():
                m_sl = re.search(r"github\.com/+([A-Za-z0-9_.\-]+/[A-Za-z0-9_.\-]+)", ru, re.I)
                if m_sl:
                    sl = re.sub(r"\.git$", "", m_sl.group(1)).lower()
                    pm = str(ar["pmcid"]).lower()
                    sn = re.sub(r"[^a-z0-9_.\-]+", "_", sl)[:65]
                    if f"{pm}__{sn}" in cloned_names:
                        verified_legacy_pairs[(pm, sl)] = f"{pm}__{sn}"
    uncloned_body_gh = []
    uncloned_ref_gh = []
    for _, r in sum_df.iterrows():
        pmcid = r["pmcid"]
        for x in json.loads(r["non_infra_urls_json"]):
            if x["kind"] in {"github_author_or_cited", "secondary_coauthor_dependency"}:
                sl_lower = x["key"].lower()
                slug_norm = re.sub(r"[^a-z0-9_.\-]+", "_", sl_lower)
                expected_exact = f"{pmcid.lower()}__{slug_norm}"
                is_cloned = (expected_exact in all_exact_names) or ((pmcid.lower(), sl_lower) in verified_legacy_pairs)
                if not is_cloned:
                    rec = {"pmcid": pmcid, "tier": r["tier"], "kind": x["kind"], "url": x["url"], "slug": x["key"]}
                    if x["in_body_not_ref"]:
                        uncloned_body_gh.append(rec)
                    else:
                        uncloned_ref_gh.append(rec)
    print(f"  Body count: {len(uncloned_body_gh)} | Ref-only count: {len(uncloned_ref_gh)}", flush=True)
    for x in uncloned_body_gh:
        print("  [BODY]", x, flush=True)
    for x in uncloned_ref_gh:
        print("  [REF] ", x, flush=True)

    (AUDIT_DIR / "api_and_nr1c_details.json").write_text(
        json.dumps({"api_results": api_results, "nr1c_report": nr1c_report, "uncloned_body_gh": uncloned_body_gh, "uncloned_ref_gh": uncloned_ref_gh}, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    print("\n=== DONE! Saved to v24_repo_completeness_audit/ ===", flush=True)


if __name__ == "__main__":
    main()
