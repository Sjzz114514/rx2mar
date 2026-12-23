"""
Pillar 5 Search Recall Audit & Zero-Drug-Filter Exhaustive Recovery:
  1. Checks if PMC `"code availability"` / `"source code"` without `"github"` adds hidden links.
  2. Executes ZERO-DRUG-FILTER exhaustive search across ALL orthographic variants of MIMIC-IV & NWICU
     with ALL major code-hosting platforms (`github/gitlab/zenodo/osf/figshare/bitbucket/codeocean`).
  3. Pulls metadata + abstracts for EVERY newly recovered PMCID (`exhaustive - old_655`) + the 12 paywalled PubMed hits!
"""
import os
import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd

OUT_DIR = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/replication_v2"


def ncbi_esearch(db: str, q: str, retmax: int = 5000):
    u = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db={db}&retmode=json&retmax={retmax}&term={urllib.parse.quote(q)}"
    d = json.loads(urllib.request.urlopen(u, timeout=25).read().decode())
    return int(d["esearchresult"]["count"]), d["esearchresult"]["idlist"]


M4_NW = '("MIMIC-IV" OR "MIMIC IV" OR "MIMIC-4" OR "MIMIC 4" OR "MIMICIV" OR "NWICU" OR "Northwestern ICU")'
CODE_HOSTS = '("github.com" OR "github" OR "gitlab.com" OR "gitlab" OR "zenodo.org" OR "zenodo" OR "osf.io" OR "figshare" OR "bitbucket.org" OR "codeocean")'

t0 = time.time()
q_exh = f"{M4_NW} AND {CODE_HOSTS}"
cnt_exh, exh_ids = ncbi_esearch("pmc", q_exh, retmax=5000)
print(f"[Exhaustive ZERO-DRUG-FILTER PMC Query] count={cnt_exh}, fetched={len(exh_ids)}", flush=True)
time.sleep(0.35)

# Check hidden "code availability" without mentioning any code host name
q_hidden = f'{M4_NW} AND ("code availability" OR "source code") NOT {CODE_HOSTS}'
cnt_hid, _ = ncbi_esearch("pmc", q_hidden, retmax=5)
print(f"[Check: 'code availability'/'source code' WITHOUT any code-host keyword]: {cnt_hid:,d}", flush=True)
time.sleep(0.35)

# Compare against old 655
old_df = pd.read_csv(OUT_DIR / "pmc_open_code_universe_raw.csv")
old_nums = set(old_df["pmcid"].astype(str).str.replace("PMC", "", regex=False))
new_nums = sorted(set(exh_ids) - old_nums, key=lambda x: int(x), reverse=True)
print(f"Old 655 overlap: {len(set(exh_ids) & old_nums)} | NEWLY RECOVERED PMCIDs (zero drug filter!): {len(new_nums)}", flush=True)

# Fetch esummary for newly recovered PMCIDs
meta = {}
pmids_to_pmc = {}
for s in range(0, len(new_nums), 150):
    batch = new_nums[s:s+150]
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
                "matched_queries": "Q_ZERO_DRUG_FILTER_RECOVERY",
                "abstract": "",
            }
            if pmid:
                pmids_to_pmc[pmid] = i
    time.sleep(0.35)

# Fill abstracts from local 4,597-paper EPMC cache first!
epmc_cache = pd.read_parquet(str(Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/literature_v2/epmc_mimic4_oa_universe_2023_2026.parquet"))
abs_cache = dict(zip(epmc_cache["pmcid"].astype(str), epmc_cache["abstract"].fillna("").astype(str)))
hit_c = 0
miss_pmids = []
for i in new_nums:
    if i not in meta:
        continue
    if abs_cache.get(meta[i]["pmcid"]):
        meta[i]["abstract"] = re.sub(r"\s+", " ", abs_cache[meta[i]["pmcid"]])[:2000]
        hit_c += 1
    elif meta[i]["pmid"]:
        miss_pmids.append(meta[i]["pmid"])
print(f"Newly recovered abstracts hit local cache: {hit_c}/{len(meta)}; fetching {len(miss_pmids)} remaining via NCBI PubMed...", flush=True)

for s in range(0, len(miss_pmids), 35):
    batch = miss_pmids[s:s+35]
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
        print(f"  WARN PubMed batch {s}: {e}", flush=True)
    time.sleep(0.35)

# Apply ultra-broad ZERO-LOSS drug/treatment/therapy Title/Abstract gate on newly recovered items!
BROAD_MED_RE = re.compile(
    r"\b("
    r"drug\w*|medic\w*|pharm\w*|prescri\w*|emar|therap\w*|treat\w*|dose|dosing|dosage|infus\w*|administ\w*|"
    r"antibiotic\w*|antimicrobial\w*|antifungal\w*|antiviral\w*|chem\w*|immunosuppress\w*|biologic\w*|"
    r"anticoag\w*|antiplatelet\w*|thromboly\w*|heparin|warfarin|enoxaparin|aspirin|clopidogrel|apixaban|rivaroxaban|"
    r"insulin|metformin|steroid\w*|corticosteroid\w*|glucocorticoid\w*|hydrocortisone|dexamethasone|methylprednisolone|prednis\w*|"
    r"vasopressor\w*|norepinephrine|epinephrine|vasopressin|dopamine|dobutamine|milrinone|phenylephrine|"
    r"diuretic\w*|furosemide|sedat\w*|propofol|dexmedetomidine|midazolam|opioid\w*|fentanyl|morphine|analges\w*|"
    r"statin\w*|beta-blocker\w*|antihypertensive\w*|acei|arb|amiodarone|antiarrhythmic\w*|antipsychotic\w*|antidepressant\w*|anticonvulsant\w*|"
    r"potassium|magnesium|calcium|albumin|bicarbonate|electrolyte\w*|fluid|crystalloid|saline|ringer|ppi|proton\s+pump|famotidine|"
    r"laxative\w*|acetaminophen|nsaid\w*|tacrolimus|vancomycin|piperacillin|cefepime|meropenem|ceftriaxone|"
    r"iv-to-oral|polypharmacy|adverse\s+drug|drug-drug|ddi|nephrotox\w*|hepatotox\w*|recommender|recommendation"
    r")\b",
    re.I,
)
REVIEW_RE = re.compile(r"\b(systematic\s+review|scoping\s+review|narrative\s+review|meta-analysis|editorial|erratum|correction|protocol\s+for|commentary)\b", re.I)

delta_rows = []
for i in new_nums:
    if i not in meta:
        continue
    r = meta[i]
    ta = f"{r['title']} {r['abstract']}"
    if REVIEW_RE.search(r["title"]):
        r["delta_gate"] = "EXCL_REVIEW_OR_PROTOCOL"
    elif (not r["abstract"]) or bool(BROAD_MED_RE.search(ta)):
        r["delta_gate"] = "DELTA_CANDIDATE_FOR_SCREEN"
    else:
        r["delta_gate"] = "EXCL_NON_MED_TA"
    delta_rows.append(r)

ddf = pd.DataFrame(delta_rows)
ddf.to_csv(OUT_DIR / "delta_zero_drug_filter_recovered.csv", index=False)
print(f"\n=== ZERO-DRUG-FILTER INCREMENTAL RECOVERY COMPLETE ({time.time()-t0:.1f}s) ===")
print(ddf["delta_gate"].value_counts().to_string())

# Also inspect ALL 12 paywalled PubMed non-PMC articles mentioning github/code!
q_pw = '("MIMIC-IV" OR "MIMIC IV" OR "MIMIC-4" OR "MIMICIV") NOT "pubmed pmc"[sb] AND ("github"[tiab] OR "gitlab"[tiab] OR "code available"[tiab] OR "open-source"[tiab])'
_, pw_ids = ncbi_esearch("pubmed", q_pw, retmax=50)
print(f"\n=== PAYWALLED PUBMED NON-PMC ARTICLES MENTIONING CODE ({len(pw_ids)}) ===")
if pw_ids:
    u_pw = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id={','.join(pw_ids)}"
    res_pw = json.loads(urllib.request.urlopen(u_pw, timeout=20).read().decode())["result"]
    for pm in pw_ids:
        if pm in res_pw:
            print(f"  PMID {pm} ({res_pw[pm].get('pubdate','')[:4]}) [{res_pw[pm].get('source','')}]: {res_pw[pm].get('title','')}")
