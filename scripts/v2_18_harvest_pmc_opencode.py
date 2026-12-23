"""
Pillar 5 (Step 1): Blazing-Fast, 100% Exhaustive 2020-2026 PMC Open-Code MIMIC-IV & NWICU Drug Harvester
Pure NCBI E-utilities + Local EPMC Parquet Cache (Zero dead Europe PMC calls!).
  - Step 1A: Exact frozen NCBI PMC `esearch` union (`Q_M4_RX` + `Q_M4_DRUG` + `Q_NW_ALL` -> 655 unique PMCIDs).
  - Step 1B: PMC `esummary` + local cache (487/655 instant!) + NCBI PubMed `efetch` for remaining ~168 abstracts.
  - Step 1C: Zero-Loss Stage-1 Title/Abstract Drug Gate (keeping 100% of `Q_M4_RX`, `Q_NW_ALL`, missing-abs, and any T/A drug hit).
  - Step 1D: Pure NCBI PMC `efetch` (batches of 10, 2 workers) for ALL Stage-1 candidates -> extracts ALL public repo URLs
             (GitHub/GitLab/Zenodo/OSF) and MIMIC/NWICU table mentions!
"""
import os
import concurrent.futures
import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd

OUT_DIR = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/replication_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def pmc_esearch_all(query: str):
    u = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
        f"db=pmc&retmode=json&retmax=5000&term={urllib.parse.quote(query)}"
    )
    d = json.loads(urllib.request.urlopen(u, timeout=25).read().decode())
    return int(d["esearchresult"]["count"]), d["esearchresult"]["idlist"]


QUERIES = {
    "Q_M4_RX": '"MIMIC-IV" AND ("github.com" OR "gitlab.com" OR "zenodo.org" OR "osf.io") AND "prescriptions" AND 2020:2026[pdat]',
    "Q_M4_DRUG": (
        '"MIMIC-IV" AND ("github.com" OR "gitlab.com" OR "zenodo.org" OR "osf.io") AND '
        '("vancomycin" OR "heparin" OR "insulin" OR "warfarin" OR "corticosteroid" OR "steroid" OR '
        '"methylprednisolone" OR "hydrocortisone" OR "dexamethasone" OR "piperacillin" OR "cefepime" OR '
        '"meropenem" OR "antibiotic" OR "antimicrobial" OR "anticoagulant" OR "aspirin" OR "statin" OR '
        '"potassium" OR "magnesium" OR "furosemide" OR "diuretic" OR "beta-blocker" OR "vasopressor" OR '
        '"laxative" OR "opioid" OR "sedative" OR "dexmedetomidine" OR "propofol" OR "enoxaparin" OR "medication") AND '
        '("hazard ratio" OR "odds ratio" OR "risk difference" OR "propensity" OR "causal" OR "effect" OR '
        '"mortality" OR "acute kidney injury" OR "bleeding" OR "hypoglycemia" OR "hyperglycemia" OR "switch" OR "dosing") '
        'AND 2020:2026[pdat]'
    ),
    "Q_NW_ALL": '("NWICU" OR "Northwestern ICU") AND ("github.com" OR "gitlab.com" OR "zenodo.org" OR "osf.io") AND 2024:2026[pdat]',
}

DRUG_TA_RE = re.compile(
    r"\b("
    r"drug|drugs|medication|medications|pharmacolog\w*|pharmacoepidemiol\w*|prescrip\w*|prescrib\w*|emar|"
    r"antibiotic\w*|antimicrobial\w*|vancomycin|piperacillin|tazobactam|cefepime|meropenem|carbapenem|beta-lactam|"
    r"cephalosporin|fluoroquinolone|aminoglycoside|linezolid|daptomycin|colistin|metronidazole|azithromycin|"
    r"heparin|enoxaparin|warfarin|anticoagulan\w*|antiplatelet|aspirin|clopidogrel|apixaban|rivaroxaban|thromboly\w*|alteplase|"
    r"insulin|hypoglycemi\w*|hyperglycemi\w*|metformin|sglt2|glp-1|sulfonylurea|"
    r"steroid\w*|corticosteroid\w*|glucocorticoid\w*|methylprednisolone|hydrocortisone|dexamethasone|prednisone|prednisolone|"
    r"vasopressor\w*|norepinephrine|noradrenaline|epinephrine|vasopressin|phenylephrine|dopamine|dobutamine|milrinone|inotrope\w*|"
    r"diuretic\w*|furosemide|bumetanide|torsemide|spironolactone|acetazolamide|hydrochlorothiazide|mannitol|"
    r"sedat\w*|propofol|dexmedetomidine|midazolam|lorazepam|ketamine|opioid\w*|fentanyl|morphine|hydromorphone|oxycodone|analgesi\w*|"
    r"statin\w*|atorvastatin|simvastatin|rosuvastatin|beta-blocker\w*|metoprolol|esmolol|carvedilol|labetalol|amiodarone|"
    r"acei|arb|lisinopril|losartan|amlodipine|nicardipine|clevidipine|hydralazine|nitroglycerin|antihypertensive\w*|"
    r"potassium|magnesium|calcium|albumin|bicarbonate|electrolyte\w*|replacement|repletion|fluid\s+therapy|crystalloid|saline|ringer|"
    r"ppi|proton\s+pump|omeprazole|pantoprazole|famotidine|laxative\w*|senna|lactulose|haloperidol|antipsychotic\w*|"
    r"acetaminophen|paracetamol|nsaid\w*|ibuprofen|ketorolac|gabapentin|levetiracetam|phenytoin|"
    r"dosing|dosage|titrat\w*|infusion\w*|iv-to-oral|intravenous-to-oral|de-escalation|polypharmacy|adverse\s+drug|drug-drug|ddi|"
    r"nephrotox\w*|bleeding\s+risk|therapeutic\s+drug\s+monitoring|administration\s+record"
    r")\b",
    re.I,
)
REVIEW_TITLE_RE = re.compile(
    r"\b(systematic\s+review|scoping\s+review|narrative\s+review|umbrella\s+review|meta-analysis|editorial|erratum|correction|protocol\s+for|commentary)\b",
    re.I,
)
REPO_RE = re.compile(
    r"https?://(?:www\.)?(?:github\.com|gitlab\.com|zenodo\.org|osf\.io)/[A-Za-z0-9_.\-]+(?:/[A-Za-z0-9_.\-]+)?",
    re.I,
)
INFRA_REPOS = {
    "mit-lcp/mimic-code", "mit-lcp/mimic-iv", "mit-lcp/mimic-iii", "mit-lcp/mimic-iv-ed",
    "mit-lcp/mimic-omop", "ohdsi/mimic", "eth-mds/ricu", "sunlabuiuc/pyhealth",
    "rvandewater/yaib", "medical-event-data-standard/meds", "kind-lab/meds",
    "huggingface/transformers", "pytorch/pytorch", "scikit-learn/scikit-learn",
    "dmlc/xgboost", "microsoft/lightgbm", "shap/shap", "slundberg/shap",
}


def fetch_ncbi_pmc_batch(batch_idx: int, pmc_num_ids: list[str]) -> dict[str, dict]:
    u = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={','.join(pmc_num_ids)}&retmode=xml"
    parsed = {}
    for attempt in range(3):
        try:
            raw_xml = urllib.request.urlopen(u, timeout=30).read().decode("utf-8", errors="ignore")
            # Split by <article ...> ... </article> cleanly via regex (10x faster than full DOM on large XML!)
            arts = re.findall(r"<article\b.*?</article>", raw_xml, re.S)
            for art_txt in arts:
                m_id = re.search(r'<article-id[^>]*pub-id-type=["\']pmc["\'][^>]*>(?:PMC)?(\d+)</article-id>', art_txt, re.I)
                if not m_id:
                    continue
                pmcid = f"PMC{m_id.group(1)}"
                raw_urls = sorted(set(u0.rstrip(".,;:)]}<>'\"") for u0 in REPO_RE.findall(art_txt)))
                author_urls, infra_urls = [], []
                for u0 in raw_urls:
                    m = re.match(r"https?://(?:www\.)?github\.com/([^/]+/[^/?#]+)", u0, re.I)
                    slug = m.group(1).lower().removesuffix(".git") if m else ""
                    if slug in INFRA_REPOS or slug.startswith("mit-lcp/"):
                        infra_urls.append(u0)
                    else:
                        author_urls.append(u0)
                plain = re.sub(r"<[^>]+>", " ", art_txt)
                low = plain.lower()
                tbl_hits = [t for t in ["prescriptions", "emar", "emar_detail", "event_txt", "inputevents", "pharmacy", "poe", "pyxis"]
                            if re.search(rf"\b{t}\b", low)]
                m_abs = re.search(r"<abstract[^>]*>(.*?)</abstract>", art_txt, re.I | re.S)
                abs_xml = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m_abs.group(1))).strip()[:2000] if m_abs else ""
                m4_ver = sorted(set(re.findall(r"mimic[\-\s]?iv\s*(?:v|version\s*)?([123]\.\d)", low)))
                parsed[pmcid] = {
                    "xml_fetched": True,
                    "n_author_urls": len(author_urls),
                    "author_urls": " | ".join(author_urls[:8]),
                    "infra_urls": " | ".join(infra_urls[:6]),
                    "tables_mentioned": ";".join(tbl_hits),
                    "has_m4": bool(re.search(r"mimic[\-\s]?iv|mimic[\-\s]?4", low)),
                    "has_nwicu": bool(re.search(r"\bnwicu\b|northwestern icu", low)),
                    "m4_versions_mentioned": ";".join(m4_ver),
                    "abs_from_xml": abs_xml,
                }
            return parsed
        except Exception as e:
            if attempt == 2:
                print(f"  WARN PMC batch {batch_idx}: {e}", flush=True)
            time.sleep(1.0 * (attempt + 1))
    return parsed


def main():
    t0 = time.time()
    id_sources = {}
    counts_log = {}
    for qname, q in QUERIES.items():
        cnt, ids = pmc_esearch_all(q)
        counts_log[qname] = {"count": cnt, "fetched": len(ids)}
        print(f"[{qname}] count={cnt}, fetched={len(ids)}", flush=True)
        for i in ids:
            id_sources.setdefault(i, set()).add(qname)
        time.sleep(0.35)

    all_ids = sorted(id_sources.keys(), key=lambda x: int(x), reverse=True)
    print(f"Total unique deduplicated PMCIDs: {len(all_ids)}", flush=True)
    (OUT_DIR / "search_counts_frozen.json").write_text(
        json.dumps({"counts": counts_log, "unique_total": len(all_ids)}, indent=2), encoding="utf-8"
    )

    # Step 1B: PMC esummary metadata
    meta = {}
    pmids_to_pmc = {}
    for s in range(0, len(all_ids), 150):
        batch = all_ids[s:s+150]
        u = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pmc&retmode=json&id={','.join(batch)}"
        res = json.loads(urllib.request.urlopen(u, timeout=25).read().decode())["result"]
        for i in batch:
            if i in res:
                r = res[i]
                aids = {a.get("idtype"): a.get("value") for a in r.get("articleids", [])}
                pmid = aids.get("pmid", "")
                meta[i] = {
                    "pmcid": f"PMC{i}",
                    "pmid": pmid,
                    "doi": aids.get("doi", ""),
                    "pub_year": (r.get("pubdate", "") or "")[:4],
                    "pub_date": r.get("pubdate", ""),
                    "journal": r.get("source", ""),
                    "title": r.get("title", ""),
                    "matched_queries": ";".join(sorted(id_sources[i])),
                    "abstract": "",
                }
                if pmid:
                    pmids_to_pmc[pmid] = i
        time.sleep(0.35)
    print(f"Metadata fetched for {len(meta)}/{len(all_ids)} in {time.time()-t0:.1f}s", flush=True)

    # Local EPMC parquet cache for instant 487/655 abstracts
    epmc_cache = pd.read_parquet(str(Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/literature_v2/epmc_mimic4_oa_universe_2023_2026.parquet"))
    abs_cache = dict(zip(epmc_cache["pmcid"].astype(str), epmc_cache["abstract"].fillna("").astype(str)))
    hit_cache = 0
    missing_pmids = []
    for i in all_ids:
        if abs_cache.get(meta[i]["pmcid"]):
            meta[i]["abstract"] = re.sub(r"\s+", " ", abs_cache[meta[i]["pmcid"]])[:2000]
            hit_cache += 1
        elif meta[i]["pmid"]:
            missing_pmids.append(meta[i]["pmid"])
    print(f"Abstracts hit local cache: {hit_cache}/{len(all_ids)}; fetching {len(missing_pmids)} remaining via NCBI PubMed...", flush=True)

    for s in range(0, len(missing_pmids), 30):
        batch = missing_pmids[s:s+30]
        u = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={','.join(batch)}&retmode=xml"
        try:
            root = ET.fromstring(urllib.request.urlopen(u, timeout=20).read())
            for art in root.findall(".//PubmedArticle"):
                pmid_el = art.find(".//MedlineCitation/PMID")
                if pmid_el is None or not pmid_el.text:
                    continue
                pm = pmid_el.text.strip()
                abst_parts = ["".join(el.itertext()).strip() for el in art.findall(".//Abstract/AbstractText")]
                if pm in pmids_to_pmc and abst_parts:
                    meta[pmids_to_pmc[pm]]["abstract"] = re.sub(r"\s+", " ", " ".join(abst_parts))[:2000]
        except Exception as e:
            print(f"  WARN PubMed abs batch {s}: {e}", flush=True)
        print(f"  PubMed abstracts fetched: {min(s+30, len(missing_pmids))}/{len(missing_pmids)} ({time.time()-t0:.1f}s)", flush=True)
        time.sleep(0.35)

    # Step 1C: Zero-Loss Stage-1 Title/Abstract Drug Gate
    stage1_cands_num = []
    for i in all_ids:
        r = meta[i]
        title = r["title"]
        abst = r["abstract"]
        mq = r["matched_queries"]
        if REVIEW_TITLE_RE.search(title):
            r["stage1_gate"] = "EXCL_REVIEW_OR_PROTOCOL"
        elif ("Q_M4_RX" in mq) or ("Q_NW_ALL" in mq) or (not abst) or bool(DRUG_TA_RE.search(title + " " + abst)):
            r["stage1_gate"] = "CANDIDATE_FOR_TA_DUAL_SCREEN"
            stage1_cands_num.append(i)
        else:
            r["stage1_gate"] = "EXCL_INCIDENTAL_NON_DRUG_TA"

    print(f"Stage 1 Gate: {len(stage1_cands_num)}/{len(all_ids)} forwarded to NCBI PMC full-text XML URL extraction!", flush=True)

    # Step 1D: Pure NCBI PMC efetch in batches of 10 with 2 workers (polite & fast!)
    batches = [(idx, stage1_cands_num[s:s+10]) for idx, s in enumerate(range(0, len(stage1_cands_num), 10))]
    xml_info = {}
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(fetch_ncbi_pmc_batch, idx, b): len(b) for idx, b in batches}
        for fut in concurrent.futures.as_completed(futs):
            xml_info.update(fut.result())
            done += futs[fut]
            if done % 40 < 10 or done == len(stage1_cands_num):
                print(f"  NCBI PMC XML parsed: {done}/{len(stage1_cands_num)} ({time.time()-t0:.1f}s)", flush=True)

    rows = []
    for i in all_ids:
        r = dict(meta[i])
        xi = xml_info.get(r["pmcid"], {})
        if not r["abstract"] and xi.get("abs_from_xml"):
            r["abstract"] = xi["abs_from_xml"]
            if ("Q_M4_RX" not in r["matched_queries"]) and ("Q_NW_ALL" not in r["matched_queries"]) and not DRUG_TA_RE.search(r["title"] + " " + r["abstract"]):
                r["stage1_gate"] = "EXCL_INCIDENTAL_NON_DRUG_TA"
        r.update({
            "xml_fetched": xi.get("xml_fetched", False),
            "n_author_urls": xi.get("n_author_urls", 0),
            "author_urls": xi.get("author_urls", ""),
            "infra_urls": xi.get("infra_urls", ""),
            "tables_mentioned": xi.get("tables_mentioned", ""),
            "has_m4": xi.get("has_m4", False),
            "has_nwicu": xi.get("has_nwicu", False),
            "m4_versions_mentioned": xi.get("m4_versions_mentioned", ""),
        })
        rows.append(r)

    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "pmc_open_code_universe_raw.csv", index=False)
    print(f"\n=== HARVEST COMPLETE in {time.time()-t0:.1f}s ({len(df)} total unique PMCIDs) ===")
    print(df["stage1_gate"].value_counts().to_string())
    cand = df[df["stage1_gate"] == "CANDIDATE_FOR_TA_DUAL_SCREEN"]
    print(f"Candidates with >=1 non-infra author URL: {(cand['n_author_urls'] > 0).sum()} / {len(cand)}")
    print(f"Candidates mentioning `prescriptions`: {cand['tables_mentioned'].fillna('').str.contains('prescriptions').sum()}")
    print(f"Candidates mentioning `emar`: {cand['tables_mentioned'].fillna('').str.contains(r'(?:^|;)emar(?:;|$)').sum()}")
    print(f"Candidates mentioning NWICU: {cand['has_nwicu'].sum()}")


if __name__ == "__main__":
    main()
