"""
Literature Audit v2.0 — Stage 3A (Fast Full-Text JATS XML + Author GitHub Audit)
& Stage 3B (Streaming-Safe Real Supplementary Material Download & Scan).
"""

from __future__ import annotations
import os

import io
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import fitz  # pymupdf
import openpyxl
import pandas as pd
from sklearn.metrics import cohen_kappa_score

OUT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/literature_v2"
HEADERS = {"User-Agent": "rx2mar-audit/2.0 (academic systematic review)"}


def http_get_bounded(url: str, timeout: int = 18, max_bytes: int = 25_000_000, retries: int = 1) -> tuple[int, bytes, bool]:
    """Bounded streaming HTTP GET so a 200MB TIFF ZIP can never hang a worker."""
    for attempt in range(retries + 1):
        req = urllib.request.Request(url, headers=HEADERS)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                sc = int(r.status)
                clen = r.headers.get("Content-Length")
                if clen and clen.isdigit() and int(clen) > max_bytes:
                    return sc, b"", True  # truncated/oversized
                buf = bytearray()
                t_start = time.time()
                while True:
                    if time.time() - t_start > timeout + 10:
                        return -2, b"", False  # read stall timeout
                    chunk = r.read(131072)
                    if not chunk:
                        break
                    buf.extend(chunk)
                    if len(buf) > max_bytes:
                        return sc, b"", True
                return sc, bytes(buf), False
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and attempt < retries:
                time.sleep(1.0)
                continue
            return int(e.code), b"", False
        except Exception:
            if attempt < retries:
                time.sleep(0.6)
                continue
            return -1, b"", False
    return -1, b"", False


def load_json_clean(path: Path) -> list[dict]:
    txt = path.read_text(encoding="utf-8").strip()
    if txt.startswith("```"):
        txt = re.sub(r"^```[a-zA-Z]*\s*", "", txt)
        txt = re.sub(r"\s*```$", "", txt)
    return json.loads(txt)


TABLE_STRICT_PATTERNS = {
    "prescriptions_table": re.compile(
        r"(\b(?:hosp|mimiciv_hosp|mimic_hosp|mimiciv|mimic_iv)\s*\.\s*prescriptions\b|"
        r"[\"'\x60\u2018\u2019\u201c\u201d]prescriptions[\"'\x60\u2018\u2019\u201c\u201d]|"
        r"\bprescriptions\s+(?:table|file|sheet|dataset|csv|database|module|record)\b|"
        r"\b(?:table|from|in)\s+prescriptions\b|"
        r"\bprescriptions\.csv\b)",
        re.I,
    ),
    "pharmacy_table": re.compile(
        r"(\b(?:hosp|mimiciv_hosp)\s*\.\s*pharmacy\b|[\"'\x60]pharmacy[\"'\x60]|\bpharmacy\s+(?:table|file|csv)\b|\bpharmacy\.csv\b|\bpharmacy_id\b)",
        re.I,
    ),
    "poe_table": re.compile(
        r"(\b(?:hosp|mimiciv_hosp)\s*\.\s*poe(?:_detail)?\b|[\"'\x60]poe(?:_detail)?[\"'\x60]|\bpoe(?:_detail)?\s+(?:table|file|csv)\b|\bpoe_id\b)",
        re.I,
    ),
    "emar_table": re.compile(r"(\bemar(?:_detail)?\b|electronic medication administration record)", re.I),
    "inputevents_table": re.compile(r"(\binputevents(?:_mv|_cv)?\b|\binput\s*events\s+table\b)", re.I),
    "pyxis_table": re.compile(r"\bpyxis\b", re.I),
    "mimic_code_concept": re.compile(
        r"(\bantibiotic\.sql\b|\bvasoactive_agent\b|\bnorepinephrine\.sql\b|\bmimiciv_derived\b|\bmimic_derived\b)",
        re.I,
    ),
}
INFRA_REPOS = {"mit-lcp/mimic-code", "mit-lcp/mimic-iv", "mit-lcp/mimic-iii", "physionet/mimic-iv"}


def extract_context_snippets(text: str, max_snips: int = 7) -> list[str]:
    pat = re.compile(
        r"(prescriptions?|emar|inputevents|pharmacy|poe\b|pyxis|mimic[- ]?iv|mimic_derived|mimiciv_derived|"
        r"medications?\s+(?:data|table|record|extract|expos|admin|prescrib|order)|"
        r"itemid|charttime|starttime|drug\s+exposure|administered|prescribed)",
        re.I,
    )
    snips, used = [], []
    for m in pat.finditer(text):
        s, e = max(0, m.start() - 120), min(len(text), m.end() + 180)
        if any(not (e < us or s > ue) for us, ue in used):
            continue
        used.append((s, e))
        snips.append(text[s:e].strip())
        if len(snips) >= max_snips:
            break
    return snips


def parse_xml_worker(row: dict) -> dict:
    pmcid = row["pmcid"]
    qr = int(row["queue_rank"])
    if not bool(row["r2_eligible"]) and row["r2_excl"] in ("biomarker_not_drug", "non_original_or_methods_only", "not_primary_drug_study"):
        return {"ok": False, "queue_rank": qr, "pmcid": pmcid, "reason": f"adjudicated_excluded_r2_{row['r2_excl']}"}

    sc, xml_bytes, _ = http_get_bounded(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML", timeout=18, max_bytes=10_000_000, retries=1)
    if sc != 200 or len(xml_bytes) < 500:
        return {"ok": False, "queue_rank": qr, "pmcid": pmcid, "reason": f"xml_fetch_failed_http_{sc}"}
    try:
        root = ET.fromstring(xml_bytes)
    except Exception as e:
        return {"ok": False, "queue_rank": qr, "pmcid": pmcid, "reason": f"xml_parse_err_{type(e).__name__}"}

    full_text = re.sub(r"\s+", " ", " ".join(root.itertext()))
    methods_parts = []
    body = root.find(".//body")
    if body is not None:
        for sec in body.findall("./sec"):
            title_el = sec.find("title")
            sec_title = (" ".join(title_el.itertext()).strip().lower()) if title_el is not None else ""
            sec_txt = re.sub(r"\s+", " ", " ".join(sec.itertext())).strip()
            if any(k in sec_title for k in ["method", "material", "data", "cohort", "patient", "exposure", "variable", "definition", "design", "study population"]):
                methods_parts.append(f"[{sec_title.upper()}] {sec_txt}")
    methods_text = "\n".join(methods_parts) if methods_parts else full_text

    if not re.search(r"MIMIC[-\s]?IV|Medical Information Mart for Intensive Care[-\s]?IV|MIMIC\s*4\b", methods_text, re.I):
        return {"ok": False, "queue_rank": qr, "pmcid": pmcid, "reason": "fulltext_methods_no_mimic4_cohort"}

    xml_supp_count = sum(1 for el in root.iter() if el.tag.split("}")[-1].lower() == "supplementary-material")
    raw_str = xml_bytes.decode("utf-8", errors="ignore")
    gh_urls = sorted(set(re.findall(r"https?://github\.com/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+", full_text + " " + raw_str)))
    gh_repos = []
    for u in gh_urls:
        mm = re.match(r"https?://github\.com/([A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+)", u)
        if mm:
            rp = mm.group(1).rstrip(".,;:)\"'<>").removesuffix(".git")
            if rp not in gh_repos:
                gh_repos.append(rp)
    infra = [r for r in gh_repos if r.lower() in INFRA_REPOS or r.lower().startswith("mit-lcp/")]
    author_repos = [r for r in gh_repos if r not in infra]

    # Check if paper claims "administered/received" vs "prescribed/ordered" in Methods
    claims_admin = bool(re.search(r"\b(administered|administration|received\s+(?:the\s+)?(?:drug|medication|heparin|statin|aspirin|antibiotic|insulin|dexmedetomidine|furosemide|thiamine|albumin|acetaminophen|vasopressor|norepinephrine|vancomycin|corticosteroid|metoprolol|propofol|morphine|ketamine|midazolam))\b", methods_text, re.I))
    claims_rx = bool(re.search(r"\b(prescribed|prescription|ordered)\b", methods_text, re.I))

    return {
        "ok": True,
        "queue_rank": qr,
        "pmcid": pmcid,
        "pmid": str(row["pmid"]),
        "pub_year": int(row["pub_year"]),
        "journal": str(row["journal"]),
        "title": str(row["title"]),
        "has_suppl_meta": str(row["has_suppl"]),
        "xml_supp_count": xml_supp_count,
        "study_drug": str(row["r2_drug"] if pd.notna(row["r2_drug"]) and row["r2_drug"] else row["r1_drug"]),
        "r1_eligible": bool(row["r1_eligible"]),
        "r2_eligible": bool(row["r2_eligible"]),
        "claims_admin_prose": claims_admin,
        "claims_rx_prose": claims_rx,
        "methods_strict_hits": {k: bool(p.search(methods_text)) for k, p in TABLE_STRICT_PATTERNS.items()},
        "fulltext_strict_hits": {k: bool(p.search(full_text)) for k, p in TABLE_STRICT_PATTERNS.items()},
        "infra_repos": infra,
        "author_repos": author_repos,
        "methods_snippets": extract_context_snippets(methods_text, max_snips=7),
    }


def extract_text_from_bytes(fname: str, data: bytes) -> str:
    fn = fname.lower()
    if not data:
        return ""
    try:
        if fn.endswith(".pdf") or data[:4] == b"%PDF":
            doc = fitz.open(stream=data, filetype="pdf")
            parts = [pg.get_text("text") for pg in doc[:25]]
            doc.close()
            return "\n".join(parts)
        if fn.endswith(".docx"):
            with zipfile.ZipFile(io.BytesIO(data)) as zf:
                return " ".join(ET.fromstring(zf.read("word/document.xml")).itertext())
        if fn.endswith(".xlsx"):
            wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True)
            out = []
            for ws in wb.worksheets[:6]:
                for i, row in enumerate(ws.iter_rows(values_only=True)):
                    if i > 200:
                        break
                    vals = [str(v) for v in row if v is not None]
                    if vals:
                        out.append(" | ".join(vals))
            wb.close()
            return "\n".join(out)
        if fn.endswith((".txt", ".csv", ".tsv", ".sql", ".py", ".r", ".md", ".xml", ".html", ".htm", ".json", ".yaml", ".yml")):
            return data.decode("utf-8", errors="replace")
        if fn.endswith(".doc"):
            return " ".join(re.findall(rb"[ -~]{5,}", data)).decode("ascii", errors="ignore")
    except Exception:
        return ""
    return ""


def download_supp_zip_worker(rec: dict) -> tuple[str, int, bytes, bool]:
    pmcid = rec["pmcid"]
    if str(rec["has_suppl_meta"]).upper() == "N" and rec["xml_supp_count"] == 0:
        return pmcid, 0, b"", False
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
    sc, data, oversized = http_get_bounded(url, timeout=18, max_bytes=20_000_000, retries=1)
    return pmcid, sc, data, oversized


def inspect_author_github_repo(repo: str) -> dict:
    sc, body, _ = http_get_bounded(f"https://api.github.com/repos/{repo}", timeout=12, retries=1)
    if sc != 200:
        return {"repo": repo, "http_status": sc, "sha": "", "files_total_code": 0, "files_fetched": 0, "files_failed": 0, "tables_found": [], "evidence": []}
    meta = json.loads(body.decode("utf-8"))
    def_br = meta.get("default_branch", "main")
    sc2, body2, _ = http_get_bounded(f"https://api.github.com/repos/{repo}/commits/{def_br}", timeout=12, retries=1)
    sha = json.loads(body2.decode("utf-8")).get("sha", def_br) if sc2 == 200 else def_br
    sc3, body3, _ = http_get_bounded(f"https://api.github.com/repos/{repo}/git/trees/{sha}?recursive=1", timeout=12, retries=1)
    if sc3 != 200:
        return {"repo": repo, "http_status": sc3, "sha": sha, "files_total_code": 0, "files_fetched": 0, "files_failed": 0, "tables_found": [], "evidence": []}
    tree = json.loads(body3.decode("utf-8")).get("tree", [])
    code_paths = [
        x["path"] for x in tree
        if x["type"] == "blob" and x.get("size", 0) < 350_000
        and x["path"].lower().endswith((".sql", ".py", ".r", ".ipynb", ".rmd", ".md", ".txt", ".sh", ".sas", ".do"))
    ]
    tables_found, evidence = set(), []
    n_ok, n_fail = 0, 0
    for fp in code_paths[:35]:
        rsc, rbytes, _ = http_get_bounded(f"https://raw.githubusercontent.com/{repo}/{sha}/{urllib.parse.quote(fp)}", timeout=12, retries=0)
        if rsc != 200:
            n_fail += 1
            continue
        n_ok += 1
        txt = rbytes.decode("utf-8", errors="replace")
        for tname in ["prescriptions", "pharmacy", "poe", "emar", "inputevents", "pyxis", "mimiciv_derived", "mimic_derived"]:
            hits = [i + 1 for i, ln in enumerate(txt.splitlines()) if re.search(rf"\b{tname}\b", ln, re.I)]
            if hits:
                tables_found.add(tname)
                evidence.append({"file": fp, "table": tname, "lines": hits[:8]})
    return {"repo": repo, "http_status": 200, "sha": sha, "files_total_code": len(code_paths), "files_fetched": n_ok, "files_failed": n_fail, "tables_found": sorted(tables_found), "evidence": evidence[:25]}


def main():
    t0 = time.time()
    m = pd.read_csv(OUT / "dual_screening_top150.csv")
    candidates = m[(m["r1_eligible"] == True) | (m["r2_eligible"] == True)].sort_values("queue_rank").to_dict("records")

    print(f"[Stage 3A] Fetching & verifying full-text JATS XML for {len(candidates)} candidates (6 threads)...", flush=True)
    res_a = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(parse_xml_worker, r) for r in candidates]
        for i, fut in enumerate(as_completed(futs), 1):
            res_a.append(fut.result())
            if i % 25 == 0 or i == len(candidates):
                print(f"  3A XML progress: {i}/{len(candidates)} ({time.time()-t0:.1f}s)", flush=True)

    res_a.sort(key=lambda x: x["queue_rank"])
    ok_all = [x for x in res_a if x["ok"]]
    excl_all = [x for x in res_a if not x["ok"]]
    verified_100 = ok_all[:100]
    for idx, r in enumerate(verified_100, 1):
        r["study_idx"] = idx
        r.pop("ok", None)
    print(f"[Stage 3A DONE in {time.time()-t0:.1f}s] Verified eligible = {len(ok_all)} -> locked first N={len(verified_100)}; excluded = {len(excl_all)}", flush=True)

    # Save Stage 3A checkpoint immediately
    pd.DataFrame(excl_all).to_csv(OUT / "fulltext_adjudication_exclusions.csv", index=False)

    # Stage 3B: Download supplementary ZIPs (5 threads, 20MB streaming cap) + parse PDF/DOCX/XLSX safely on main thread!
    t1 = time.time()
    print(f"\n[Stage 3B] Downloading & scanning REAL supplementary files for N={len(verified_100)} verified studies...", flush=True)
    supp_map = {}
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = {ex.submit(download_supp_zip_worker, r): r["pmcid"] for r in verified_100}
        for i, fut in enumerate(as_completed(futs), 1):
            pmcid, sc, data, oversized = fut.result()
            supp_map[pmcid] = (sc, data, oversized)
            if i % 20 == 0 or i == len(verified_100):
                print(f"  3B Supp download: {i}/{len(verified_100)} ({time.time()-t1:.1f}s)", flush=True)

    # Parse downloaded ZIPs cleanly on main thread (100% PyMuPDF thread-safe!)
    for r in verified_100:
        sc, data, oversized = supp_map[r["pmcid"]]
        files_scanned = []
        combined = []
        if sc == 0:
            status = "no_supplement_declared"
        elif oversized:
            status = "supplement_oversized_gt20MB"
        elif sc == 200 and len(data) > 100:
            try:
                with zipfile.ZipFile(io.BytesIO(data)) as zf:
                    for info in zf.infolist():
                        if info.is_dir() or info.file_size > 15_000_000:
                            continue
                        fn = info.filename
                        if fn.lower().endswith((".jpg", ".jpeg", ".png", ".tif", ".tiff", ".eps", ".svg", ".mp4")):
                            files_scanned.append({"file": fn, "bytes": info.file_size, "chars": 0, "img": True})
                            continue
                        fb = zf.read(fn)
                        ft = extract_text_from_bytes(fn, fb)
                        files_scanned.append({"file": fn, "bytes": len(fb), "chars": len(ft), "img": False})
                        if ft:
                            combined.append(f"=== {fn} ===\n{ft}")
                status = "supplement_downloaded_and_scanned" if files_scanned else "supplement_zip_empty"
            except zipfile.BadZipFile:
                status = "supplement_bad_zip"
        elif sc == 404:
            status = "supplement_inaccessible_epmc_404" if r["xml_supp_count"] > 0 else "no_epmc_supplement_file"
        else:
            status = f"supplement_inaccessible_http_{sc}"

        supp_txt = "\n".join(combined)
        r["supp_status"] = status
        r["supp_files_scanned"] = len(files_scanned)
        r["supp_text_files_scanned"] = sum(1 for x in files_scanned if x["chars"] > 0)
        r["supp_chars_extracted"] = len(supp_txt)
        r["supp_strict_hits"] = {k: bool(p.search(supp_txt)) for k, p in TABLE_STRICT_PATTERNS.items()}
        r["supp_snippets"] = extract_context_snippets(supp_txt, max_snips=5) if supp_txt else []

    # Stage 3C: Inspect author-specific GitHub repos
    t2 = time.time()
    all_auth_repos = sorted({rp for r in verified_100 for rp in r["author_repos"]})
    print(f"\n[Stage 3C] Auditing {len(all_auth_repos)} unique author-specific GitHub repos...", flush=True)
    gh_cache = {}
    for rp in all_auth_repos:
        gh_cache[rp] = inspect_author_github_repo(rp)
        print(f"  GH {rp}: http={gh_cache[rp]['http_status']} files={gh_cache[rp]['files_fetched']}/{gh_cache[rp]['files_total_code']} tables={gh_cache[rp]['tables_found']}", flush=True)
    for r in verified_100:
        r["author_repo_audits"] = [gh_cache[rp] for rp in r["author_repos"]]

    # Save full evidence packets & flat CSV
    (OUT / "verified_100_evidence_packets.json").write_text(json.dumps(verified_100, indent=1, ensure_ascii=False), encoding="utf-8")
    flat = []
    for r in verified_100:
        any_m = [k for k, v in r["methods_strict_hits"].items() if v]
        any_f = [k for k, v in r["fulltext_strict_hits"].items() if v]
        any_s = [k for k, v in r["supp_strict_hits"].items() if v]
        code_tabs = sorted({t for ra in r["author_repo_audits"] for t in ra.get("tables_found", [])})
        flat.append({
            "study_idx": r["study_idx"],
            "queue_rank": r["queue_rank"],
            "pmcid": r["pmcid"],
            "pub_year": r["pub_year"],
            "journal": r["journal"],
            "study_drug": r["study_drug"],
            "title": r["title"],
            "claims_admin_prose": int(r["claims_admin_prose"]),
            "claims_rx_prose": int(r["claims_rx_prose"]),
            "supp_status": r["supp_status"],
            "supp_files_scanned": r["supp_files_scanned"],
            "supp_text_files_scanned": r["supp_text_files_scanned"],
            "supp_chars_extracted": r["supp_chars_extracted"],
            "methods_tables": ";".join(any_m),
            "fulltext_tables": ";".join(any_f),
            "supp_tables": ";".join(any_s),
            "infra_repos": ";".join(r["infra_repos"]),
            "author_repos": ";".join(r["author_repos"]),
            "author_code_tables": ";".join(code_tabs),
        })
    df = pd.DataFrame(flat)
    df.to_csv(OUT / "verified_100_prelim_extraction.csv", index=False)

    print(f"\n=== ALL STAGE 3 COMPLETE ({time.time()-t0:.1f}s total) ===", flush=True)
    print("\nSupplementary Material Audit Status (N=100):")
    print(df["supp_status"].value_counts().to_string())

    def has_tok(row, tok):
        combo = f"{row['methods_tables']};{row['supp_tables']};{row['author_code_tables']}".lower()
        return tok in combo

    n_emar = int(df.apply(lambda x: has_tok(x, "emar"), axis=1).sum())
    n_rx = int(df.apply(lambda x: has_tok(x, "prescriptions"), axis=1).sum())
    n_inp = int(df.apply(lambda x: has_tok(x, "inputevents"), axis=1).sum())
    n_pharm = int(df.apply(lambda x: has_tok(x, "pharmacy"), axis=1).sum())
    n_poe = int(df.apply(lambda x: has_tok(x, "poe"), axis=1).sum())
    n_der = int(df.apply(lambda x: has_tok(x, "mimic_code") or has_tok(x, "mimic_derived") or has_tok(x, "mimiciv_derived"), axis=1).sum())
    n_any = int(df.apply(lambda x: bool(x["methods_tables"] or x["supp_tables"] or x["author_code_tables"]), axis=1).sum())
    n_emar_full = int(df["fulltext_tables"].str.contains("emar", case=False, na=False).sum())

    print(f"\nSTRICT TABLE VERIFICATION ACROSS METHODS + REAL SUPPLEMENTS + AUTHOR CODE (N={len(df)}):")
    print(f"  Uses eMAR (Methods / Supp / Author Code):         {n_emar}/{len(df)}")
    print(f"  Mentions eMAR anywhere in Full Text XML:          {n_emar_full}/{len(df)}")
    print(f"  Explicitly names prescriptions table / code:      {n_rx}/{len(df)}")
    print(f"  Explicitly names inputevents table / code:        {n_inp}/{len(df)}")
    print(f"  Explicitly names pharmacy table / code:           {n_pharm}/{len(df)}")
    print(f"  Explicitly names poe table / code:                {n_poe}/{len(df)}")
    print(f"  References mimic_derived / mimic-code concept:    {n_der}/{len(df)}")
    print(f"  Explicitly names ANY table (Methods/Supp/Code):   {n_any}/{len(df)}")
    print(f"  NO explicit MIMIC-IV table even after Supp+Code:  {len(df)-n_any}/{len(df)}")
    print(f"  Author-specific GitHub repos linked:              {int((df['author_repos']!='').sum())}/{len(df)}")
    print(f"  Generic MIT-LCP infra repos linked:               {int((df['infra_repos']!='').sum())}/{len(df)}")


if __name__ == "__main__":
    main()
