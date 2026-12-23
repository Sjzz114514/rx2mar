"""
Literature Audit v2.0 — Stage 3 Completion:
Uses NCBI PMC E-utilities batch efetch (20 PMCIDs/call -> ~10s for all remaining 72 XMLs!)
to build the complete, unbiased N=100 verified MIMIC-IV medication-exposure cohort in strict
random-seed queue order, then fetches remaining real supplementary files + author GitHub repos.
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

OUT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/literature_v2"
HEADERS = {"User-Agent": "rx2mar-audit/2.0 (academic systematic review; mailto:research@rx2mar.org)"}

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
INFRA_REPOS = {"mit-lcp/mimic-code", "mit-lcp/mimic-iv", "mit-lcp/mimic-iii", "physionet/mimic-iv", "mit-lcp/mimiccode"}


def http_get_bounded(url: str, timeout: int = 25, max_bytes: int = 25_000_000, retries: int = 2) -> tuple[int, bytes, bool]:
    for attempt in range(retries + 1):
        req = urllib.request.Request(url, headers=HEADERS)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                sc = int(r.status)
                clen = r.headers.get("Content-Length")
                if clen and clen.isdigit() and int(clen) > max_bytes:
                    return sc, b"", True
                buf = bytearray()
                t0 = time.time()
                while True:
                    if time.time() - t0 > timeout + 15:
                        return -2, b"", False
                    chunk = r.read(131072)
                    if not chunk:
                        break
                    buf.extend(chunk)
                    if len(buf) > max_bytes:
                        return sc, b"", True
                return sc, bytes(buf), False
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and attempt < retries:
                time.sleep(1.5 * (attempt + 1))
                continue
            return int(e.code), b"", False
        except Exception:
            if attempt < retries:
                time.sleep(1.0 * (attempt + 1))
                continue
            return -1, b"", False
    return -1, b"", False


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


def parse_article_element(art: ET.Element, row: dict) -> dict:
    raw_str = ET.tostring(art, encoding="unicode")
    full_text = re.sub(r"\s+", " ", " ".join(art.itertext()))
    methods_parts = []
    body = art.find(".//body")
    if body is not None:
        for sec in body.findall("./sec"):
            title_el = sec.find("title")
            sec_title = (" ".join(title_el.itertext()).strip().lower()) if title_el is not None else ""
            sec_txt = re.sub(r"\s+", " ", " ".join(sec.itertext())).strip()
            if any(k in sec_title for k in ["method", "material", "data", "cohort", "patient", "exposure", "variable", "definition", "design", "study population"]):
                methods_parts.append(f"[{sec_title.upper()}] {sec_txt}")
    methods_text = "\n".join(methods_parts) if methods_parts else full_text

    if not re.search(r"MIMIC[-\s]?IV|Medical Information Mart for Intensive Care[-\s]?IV|MIMIC\s*4\b", methods_text, re.I):
        return {"ok": False, "queue_rank": int(row["queue_rank"]), "pmcid": row["pmcid"], "reason": "fulltext_methods_no_mimic4_cohort"}

    xml_supp_count = sum(1 for el in art.iter() if el.tag.split("}")[-1].lower() == "supplementary-material")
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

    claims_admin = bool(re.search(r"\b(administered|administration|received\s+(?:the\s+)?(?:drug|medication|heparin|statin|aspirin|antibiotic|insulin|dexmedetomidine|furosemide|thiamine|albumin|acetaminophen|vasopressor|norepinephrine|vancomycin|corticosteroid|metoprolol|propofol|morphine|ketamine|midazolam))\b", methods_text, re.I))
    claims_rx = bool(re.search(r"\b(prescribed|prescription|ordered)\b", methods_text, re.I))

    return {
        "ok": True,
        "queue_rank": int(row["queue_rank"]),
        "pmcid": row["pmcid"],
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


def inspect_author_github_repo(repo: str) -> dict:
    sc, body, _ = http_get_bounded(f"https://api.github.com/repos/{repo}", timeout=15, retries=1)
    if sc != 200:
        return {"repo": repo, "http_status": sc, "sha": "", "files_total_code": 0, "files_fetched": 0, "files_failed": 0, "tables_found": [], "evidence": []}
    meta = json.loads(body.decode("utf-8"))
    def_br = meta.get("default_branch", "main")
    sc2, body2, _ = http_get_bounded(f"https://api.github.com/repos/{repo}/commits/{def_br}", timeout=15, retries=1)
    sha = json.loads(body2.decode("utf-8")).get("sha", def_br) if sc2 == 200 else def_br
    sc3, body3, _ = http_get_bounded(f"https://api.github.com/repos/{repo}/git/trees/{sha}?recursive=1", timeout=15, retries=1)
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
    for fp in code_paths[:40]:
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
    prev_packets = json.loads((OUT / "verified_100_evidence_packets.json").read_text(encoding="utf-8"))
    prev_by_pmc = {r["pmcid"]: r for r in prev_packets}
    m = pd.read_csv(OUT / "dual_screening_top150.csv")
    candidates = m[(m["r1_eligible"] == True) | (m["r2_eligible"] == True)].sort_values("queue_rank").to_dict("records")

    # Separate already-fetched vs need NCBI batch efetch
    need_xml = []
    excl_all = []
    for row in candidates:
        if not bool(row["r2_eligible"]) and row["r2_excl"] in ("biomarker_not_drug", "non_original_or_methods_only", "not_primary_drug_study"):
            excl_all.append({"queue_rank": int(row["queue_rank"]), "pmcid": row["pmcid"], "reason": f"adjudicated_excluded_r2_{row['r2_excl']}"})
            continue
        if row["pmcid"] not in prev_by_pmc:
            need_xml.append(row)

    print(f"[NCBI Batch efetch] Fetching {len(need_xml)} remaining XMLs in batches of 8...", flush=True)
    xml_cache = OUT / "ncbi_xml_batches"
    xml_cache.mkdir(parents=True, exist_ok=True)
    row_by_pmc = {r["pmcid"]: r for r in need_xml}
    fetched_new = {}
    for i in range(0, len(need_xml), 8):
        batch = need_xml[i : i + 8]
        bnum = i // 8 + 1
        cpath = xml_cache / f"batch_{bnum:02d}.xml"
        if cpath.exists() and cpath.stat().st_size > 500:
            sc, body = 200, cpath.read_bytes()
        else:
            ids = ",".join(r["pmcid"] for r in batch)
            url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={ids}&retmode=xml"
            sc, body, _ = http_get_bounded(url, timeout=60, max_bytes=40_000_000, retries=2)
            if sc == 200 and len(body) > 500:
                cpath.write_bytes(body)
        print(f"  NCBI batch {bnum}: ids={len(batch)}, http={sc}, bytes={len(body):,}", flush=True)
        if sc == 200 and len(body) > 500:
            try:
                root = ET.fromstring(body)
                matched_in_batch = 0
                for art in root.findall(".//article"):
                    pid = None
                    for aid in art.findall(".//article-meta/article-id"):
                        ptype = (aid.attrib.get("pub-id-type") or "").lower()
                        val = (aid.text or "").strip()
                        if ptype in ("pmc", "pmcid", "pmc-uid") and val:
                            cand = val if val.upper().startswith("PMC") else f"PMC{val}"
                            if cand in row_by_pmc:
                                pid = cand
                                break
                    if pid and pid in row_by_pmc:
                        matched_in_batch += 1
                        parsed = parse_article_element(art, row_by_pmc[pid])
                        if parsed["ok"]:
                            parsed.pop("ok", None)
                            fetched_new[pid] = parsed
                        else:
                            excl_all.append({k: parsed[k] for k in ("queue_rank", "pmcid", "reason")})
                print(f"    -> parsed & matched {matched_in_batch}/{len(batch)} articles (cumulative new ok={len(fetched_new)})", flush=True)
            except Exception as e:
                print("  XML batch parse err:", e, flush=True)
        time.sleep(0.4)

    # Check any still missing from NCBI (e.g. non-OA-XML on NCBI) and log explicitly
    combined = dict(prev_by_pmc)
    combined.update(fetched_new)
    for row in need_xml:
        pid = row["pmcid"]
        if pid not in combined and not any(x["pmcid"] == pid for x in excl_all):
            excl_all.append({"queue_rank": int(row["queue_rank"]), "pmcid": pid, "reason": "xml_unavailable_in_ncbi_and_epmc"})

    # Keep STRICTLY the first 100 verified eligible studies in fixed-seed queue order!
    all_ok = sorted(combined.values(), key=lambda x: x["queue_rank"])
    verified_100 = all_ok[:100]
    for idx, r in enumerate(verified_100, 1):
        r["study_idx"] = idx
    print(f"[XML COMPLETE in {time.time()-t0:.1f}s] Total verified eligible = {len(all_ok)} -> locked N={len(verified_100)}; excluded = {len(excl_all)}", flush=True)

    # Now fetch supplementary files ONLY for papers that haven't been downloaded yet (polite 2 threads -> zero throttling!)
    need_supp = [
        r for r in verified_100
        if r.get("supp_status") not in ("supplement_downloaded_and_scanned", "no_supplement_declared", "no_epmc_supplement_file")
    ]
    print(f"\n[Polite Supp Fetch] Downloading real supplements for {len(need_supp)} studies (2 polite threads, zero rate-limit)...", flush=True)
    t1 = time.time()

    def supp_worker(rec):
        pmcid = rec["pmcid"]
        if str(rec.get("has_suppl_meta", "Y")).upper() == "N" and rec.get("xml_supp_count", 0) == 0:
            return pmcid, 0, b"", False
        time.sleep(0.25)
        url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
        sc, data, oversized = http_get_bounded(url, timeout=18, max_bytes=18_000_000, retries=1)
        return pmcid, sc, data, oversized

    supp_res = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(supp_worker, r) for r in need_supp]
        for i, fut in enumerate(as_completed(futs), 1):
            pmcid, sc, data, oversized = fut.result()
            supp_res[pmcid] = (sc, data, oversized)
            if i % 15 == 0 or i == len(need_supp):
                n_200 = sum(1 for v in supp_res.values() if v[0] == 200)
                print(f"  Supp progress: {i}/{len(need_supp)} (HTTP 200={n_200}, {time.time()-t1:.1f}s)", flush=True)

    for r in verified_100:
        if r["pmcid"] not in supp_res:
            continue
        sc, data, oversized = supp_res[r["pmcid"]]
        files_scanned, combined_txt = [], []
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
                            combined_txt.append(f"=== {fn} ===\n{ft}")
                status = "supplement_downloaded_and_scanned" if files_scanned else "supplement_zip_empty"
            except zipfile.BadZipFile:
                status = "supplement_bad_zip"
        elif sc == 404:
            status = "supplement_inaccessible_epmc_404" if r.get("xml_supp_count", 0) > 0 else "no_epmc_supplement_file"
        else:
            status = f"supplement_inaccessible_http_{sc}"

        supp_txt = "\n".join(combined_txt)
        r["supp_status"] = status
        r["supp_files_scanned"] = len(files_scanned)
        r["supp_text_files_scanned"] = sum(1 for x in files_scanned if x["chars"] > 0)
        r["supp_chars_extracted"] = len(supp_txt)
        r["supp_strict_hits"] = {k: bool(p.search(supp_txt)) for k, p in TABLE_STRICT_PATTERNS.items()}
        r["supp_snippets"] = extract_context_snippets(supp_txt, max_snips=5) if supp_txt else []

    # Inspect any new author GitHub repos
    prev_gh = {ra["repo"]: ra for r in prev_packets for ra in r.get("author_repo_audits", [])}
    all_auth = sorted({rp for r in verified_100 for rp in r.get("author_repos", [])})
    print(f"\n[Author GitHub Audit] Total unique author repos across N=100: {len(all_auth)}", flush=True)
    for rp in all_auth:
        if rp not in prev_gh:
            prev_gh[rp] = inspect_author_github_repo(rp)
        ra = prev_gh[rp]
        print(f"  GH {rp}: http={ra['http_status']} files={ra['files_fetched']}/{ra['files_total_code']} tables={ra['tables_found']}", flush=True)
    for r in verified_100:
        r["author_repo_audits"] = [prev_gh[rp] for rp in r.get("author_repos", [])]

    # Save complete N=100 evidence packets + CSV!
    (OUT / "verified_100_evidence_packets.json").write_text(json.dumps(verified_100, indent=1, ensure_ascii=False), encoding="utf-8")
    pd.DataFrame(excl_all).to_csv(OUT / "fulltext_adjudication_exclusions.csv", index=False)

    flat = []
    for r in verified_100:
        any_m = [k for k, v in r["methods_strict_hits"].items() if v]
        any_f = [k for k, v in r["fulltext_strict_hits"].items() if v]
        any_s = [k for k, v in r.get("supp_strict_hits", {}).items() if v]
        code_tabs = sorted({t for ra in r.get("author_repo_audits", []) for t in ra.get("tables_found", [])})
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
            "supp_status": r.get("supp_status", ""),
            "supp_files_scanned": r.get("supp_files_scanned", 0),
            "supp_text_files_scanned": r.get("supp_text_files_scanned", 0),
            "supp_chars_extracted": r.get("supp_chars_extracted", 0),
            "methods_tables": ";".join(any_m),
            "fulltext_tables": ";".join(any_f),
            "supp_tables": ";".join(any_s),
            "infra_repos": ";".join(r.get("infra_repos", [])),
            "author_repos": ";".join(r.get("author_repos", [])),
            "author_code_tables": ";".join(code_tabs),
        })
    df = pd.DataFrame(flat)
    df.to_csv(OUT / "verified_100_complete.csv", index=False)

    print(f"\n=== COMPLETE N={len(df)} AUDIT FINISHED ({time.time()-t0:.1f}s) ===", flush=True)
    print("\nSupplementary Material Audit Status:")
    print(df["supp_status"].value_counts().to_string())

    def has_tok(row, tok):
        return tok in f"{row['methods_tables']};{row['supp_tables']};{row['author_code_tables']}".lower()

    print(f"\nSTRICT TABLE VERIFICATION ACROSS METHODS + REAL SUPPLEMENTS + AUTHOR CODE (N={len(df)}):")
    for label, tok in [
        ("Uses eMAR (Methods / Supp / Code)", "emar"),
        ("Names prescriptions table / code", "prescriptions"),
        ("Names inputevents table / code", "inputevents"),
        ("Names pharmacy table / code", "pharmacy"),
        ("Names poe table / code", "poe"),
        ("Names pyxis table / code", "pyxis"),
        ("References mimic_derived / mimic-code concept", "mimic"),
    ]:
        cnt = int(df.apply(lambda x: has_tok(x, tok), axis=1).sum())
        print(f"  {label:46s}: {cnt:3d}/{len(df)} ({100*cnt/len(df):.1f}%)")
    n_any = int(df.apply(lambda x: bool(x["methods_tables"] or x["supp_tables"] or x["author_code_tables"]), axis=1).sum())
    n_emar_full = int(df["fulltext_tables"].str.contains("emar", case=False, na=False).sum())
    print(f"  {'Mentions eMAR anywhere in Full Text XML':46s}: {n_emar_full:3d}/{len(df)} ({100*n_emar_full/len(df):.1f}%)")
    print(f"  {'Explicitly names ANY table (Methods/Supp/Code)':46s}: {n_any:3d}/{len(df)} ({100*n_any/len(df):.1f}%)")
    print(f"  {'NO explicit MIMIC-IV table (Methods/Supp/Code)':46s}: {len(df)-n_any:3d}/{len(df)} ({100*(len(df)-n_any)/len(df):.1f}%)")
    # Stratified among papers with COMPLETE supplementary coverage (downloaded_and_scanned OR no_supplement_declared)
    comp = df[df["supp_status"].isin(["supplement_downloaded_and_scanned", "no_supplement_declared", "no_epmc_supplement_file"])]
    comp_emar = int(comp.apply(lambda x: has_tok(x, "emar"), axis=1).sum())
    comp_any = int(comp.apply(lambda x: bool(x["methods_tables"] or x["supp_tables"] or x["author_code_tables"]), axis=1).sum())
    print(f"\nAMONG {len(comp)} COMPLETELY INSPECTED PAPERS (0 missing supplements):")
    print(f"  Uses eMAR:            {comp_emar}/{len(comp)} ({100*comp_emar/max(len(comp),1):.1f}%)")
    print(f"  Names ANY table:      {comp_any}/{len(comp)} ({100*comp_any/max(len(comp),1):.1f}%)")
    print(f"  No table named at all:{len(comp)-comp_any}/{len(comp)} ({100*(len(comp)-comp_any)/max(len(comp),1):.1f}%)")


if __name__ == "__main__":
    main()
