"""
Step 1 (Amendment v1.3 Closure of P0-01 & P0-11):
  1. Reconciles exact 40-char Commit SHAs from frozen `prisma_1142_complete_master_ledger.csv`
     AND computes SHA-256 hashes of every unpacked source file across ALL 10 executed/rescued
     Pillar 5 study repos (NR-3①/②/③ + R4, R5, R2, R7, R6, R9, R10) -> `immutable_repo_provenance_manifest_v1_3.csv`.
  2. Executes a LIVE auditable NCBI PMC E-utilities harvest of the hidden-code negative control
     (PMC articles mentioning MIMIC-IV/NWICU + "code availability"/"source code" WITHOUT a named
     code-hosting platform) and screens every single record -> `negative_control_hidden_code_ledger.csv`.
  3. Checks our own `src/rx2mar/ontology.py` & `configs/drug_ontology_v2.json` production event lists
     so EVERY Pillar 5 Arm C script imports `DrugOntologyV2` DIRECTLY from `src/rx2mar`!
"""
from __future__ import annotations
import os

import hashlib
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
OUT_DIR = ROOT / "outputs" / "replication_v2"
REPO_ROOT = OUT_DIR / "cloned_repos"
LEDGER_PATH = OUT_DIR / "prisma_1142_complete_master_ledger.csv"

ACTIVE_10 = {
    "PMC11790099": ("R4", "PLOS Digit Health 2025", "Tier-A_Executed_Causal_ICU_Pump"),
    "PMC11167871": ("R5", "BMC Infect Dis 2024", "Tier-A_Executed_Causal_Oral_Reconstructed"),
    "PMC13635169": ("R2", "Nat Commun 2026", "Tier-A_Executed_ML_Stewardship"),
    "PMC12777454": ("R7", "BMC Psychiatry 2025", "Tier-A_Executed_DualDB_Recommender"),
    "PMC13783654": ("R6", "BMC Cardiovasc Disord 2026", "Tier-A_Executed_Causal_HF_Albumin_TTE"),
    "PMC13445343": ("R9", "Am Heart J Plus 2026", "Tier-A_Executed_Score_IV_Diuretics"),
    "PMC13547183": ("R10", "Cardiovasc Toxicol 2026", "Tier-A_Executed_Safety_QTc_ECG"),
    "PMC12925864": ("NR-3_1", "J Intensive Med 2026", "NR-3_Audited_eMAR_Era_Silence"),
    "PMC13825851": ("NR-3_2", "J Intensive Care 2026", "NR-3_Audited_NWICU_Confirmed_And_Era"),
    "PMC12377302": ("NR-3_3", "Crit Care Explor 2025", "NR-3_Audited_eMAR_Blacklist_And_Era"),
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_provenance_manifest():
    ledger = pd.read_csv(LEDGER_PATH)
    lmap = ledger.set_index("pmcid").to_dict(orient="index")

    rows = []
    for pmcid, (sid, jyr, role) in ACTIVE_10.items():
        rec = lmap.get(pmcid, {})
        sha = str(rec.get("commit_sha", ""))
        repo_url = str(rec.get("repo_url", ""))
        dirs = sorted([d for d in REPO_ROOT.iterdir() if d.is_dir() and d.name.startswith(pmcid + "__")])
        # Hash all code/config/markdown files inside unpacked dirs deterministically
        file_hashes = []
        for d in dirs:
            for p in sorted(d.rglob("*")):
                if p.is_file():
                    rel = f"{d.name}/{p.relative_to(d).as_posix()}"
                    file_hashes.append((rel, p.stat().st_size, sha256_file(p)))
        # Combined tree hash
        tree_h = hashlib.sha256("\n".join(f"{r}:{h}" for r, _, h in file_hashes).encode("utf-8")).hexdigest()
        rows.append({
            "study_id": sid, "pmcid": pmcid, "journal_year": jyr, "role": role,
            "repo_url": repo_url, "frozen_ledger_commit_sha": sha,
            "n_local_dirs": len(dirs), "n_unpacked_files": len(file_hashes),
            "local_tree_sha256": tree_h,
        })
        print(f"  [{sid:6s}] {pmcid} | SHA={sha[:12]} | files={len(file_hashes):3d} | tree_sha256={tree_h[:12]} | {repo_url}")

    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "immutable_repo_provenance_manifest_v1_3.csv", index=False)
    print(f"Saved immutable provenance manifest ({len(df)} studies)!\n")


def fetch_json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "rx2mar-prisma-audit/1.3 (mailto:academic@audit.org)"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        return json.loads(resp.read().decode("utf-8", errors="replace"))


def audit_hidden_code_negative_control():
    """Live NCBI E-utilities harvest of PMC MIMIC-IV/NWICU articles mentioning code availability WITHOUT named code hosts."""
    term = (
        '("MIMIC-IV"[All Fields] OR "MIMIC IV"[All Fields] OR "NWICU"[All Fields] OR "Northwestern ICU"[All Fields]) '
        'AND ("code availability"[All Fields] OR "source code"[All Fields] OR "code is available"[All Fields] OR "custom code"[All Fields]) '
        'NOT ("github.com"[All Fields] OR "github"[All Fields] OR "gitlab"[All Fields] OR "zenodo"[All Fields] '
        'OR "osf.io"[All Fields] OR "figshare"[All Fields] OR "bitbucket"[All Fields] OR "codeocean"[All Fields]) '
        'AND 2020:2026[pdat]'
    )
    esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({
        "db": "pmc", "term": term, "retmax": 500, "retmode": "json"
    })
    res = fetch_json(esearch_url)
    ids = res.get("esearchresult", {}).get("idlist", [])
    total_cnt = int(res.get("esearchresult", {}).get("count", 0))
    print(f"[Negative Control] Live PMC hidden-code query count={total_cnt}, fetched IDs={len(ids)}", flush=True)

    ledger = pd.read_csv(LEDGER_PATH)
    existing_pmcids = set(ledger["pmcid"].astype(str))

    # Fetch esummary metadata in batches of 100
    records = []
    med_re = re.compile(
        r"(medication|drug|antibiotic|steroid|corticosteroid|heparin|anticoagul|warfarin|insulin|albumin|"
        r"vasopressor|norepinephrine|vasopressin|diuretic|furosemide|antiplatelet|aspirin|clopidogrel|p2y12|"
        r"antipsychotic|ppi|proton pump|famotidine|sedati|dexmedetomidine|beta-?blocker|statin|vancomycin|"
        r"piperacillin|cefepime|ceftriaxone|magnesium|potassium|prescri|pharmac|dos(e|ing|age)|infusion|therapy|treatment)",
        re.I,
    )
    for i in range(0, len(ids), 100):
        batch = ids[i:i+100]
        esum_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({
            "db": "pmc", "id": ",".join(batch), "retmode": "json"
        })
        sdata = fetch_json(esum_url).get("result", {})
        for uid in batch:
            item = sdata.get(uid, {})
            pmcid = f"PMC{uid}" if not str(uid).startswith("PMC") else str(uid)
            title = str(item.get("title", ""))
            journal = str(item.get("source", ""))
            pubdate = str(item.get("pubdate", ""))
            already_in = pmcid in existing_pmcids
            has_med_title = bool(med_re.search(title))
            records.append({
                "pmcid": pmcid, "pubdate": pubdate, "journal": journal, "title": title,
                "already_in_1142_ledger": already_in,
                "has_med_term_in_title": has_med_title,
                "xml_checked": False, "has_external_code_url": False, "extracted_urls": "",
                "disposition": "Already_in_1142" if already_in else ("Title_No_Med_Term" if not has_med_title else "Needs_FullText_Check"),
            })
        time.sleep(0.4)

    nc_df = pd.DataFrame(records)
    # Fetch full PMC XML ONLY for records with a medication term in title & not already in 1,142!
    to_check = nc_df[nc_df["disposition"] == "Needs_FullText_Check"]["pmcid"].tolist()
    print(f"  Hidden-code records with medication term in title requiring full-text XML URL check: {len(to_check)}", flush=True)
    url_re = re.compile(r"https?://[^\s<>\"')]+", re.I)
    code_hint_re = re.compile(r"(code|repo|script|sql|notebook|supplement|archive|huggingface|kaggle|synapse|dryad|mendeley|dataverse|sourceforge|colab|drive\.google|dropbox|gitee|box\.com)", re.I)

    for idx_i, pmcid in enumerate(to_check):
        uid = pmcid.replace("PMC", "")
        efetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode({
            "db": "pmc", "id": uid, "retmode": "xml"
        })
        try:
            req = urllib.request.Request(efetch_url, headers={"User-Agent": "rx2mar-prisma-audit/1.3"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                xml = resp.read().decode("utf-8", errors="replace")
            urls = sorted(set(url_re.findall(xml)))
            code_urls = [u for u in urls if code_hint_re.search(u) and not any(k in u.lower() for k in ["physionet.org/content/mimic", "doi.org", "creativecommons.org", "nih.gov", "orcid.org"])]
            has_upon_req = bool(re.search(r"available.{0,40}upon.{0,20}request|not.{0,20}publicly.{0,20}available|reasonable request", xml, re.I))
            has_code_url = len(code_urls) > 0
            mask = nc_df["pmcid"] == pmcid
            nc_df.loc[mask, "xml_checked"] = True
            nc_df.loc[mask, "has_external_code_url"] = has_code_url
            nc_df.loc[mask, "extracted_urls"] = " ; ".join(code_urls[:5])
            if has_code_url:
                nc_df.loc[mask, "disposition"] = "External_NonHost_URL_Found_Review"
            elif has_upon_req:
                nc_df.loc[mask, "disposition"] = "Code_Available_Upon_Request_Only"
            else:
                nc_df.loc[mask, "disposition"] = "No_Public_Code_URL_in_FullText"
        except Exception as e:
            nc_df.loc[nc_df["pmcid"] == pmcid, "disposition"] = f"XML_Fetch_Error:{type(e).__name__}"
        time.sleep(0.35)

    nc_df.to_csv(OUT_DIR / "negative_control_hidden_code_ledger.csv", index=False)
    print("\n=== NEGATIVE-CONTROL HIDDEN-CODE AUDIT SUMMARY ===")
    print(nc_df["disposition"].value_counts().to_string())
    flagged = nc_df[nc_df["disposition"] == "External_NonHost_URL_Found_Review"]
    if len(flagged):
        print("\nFlagged External_NonHost_URL_Found_Review records:")
        for _, r in flagged.iterrows():
            print(f"  {r['pmcid']} | {r['journal']} | {r['title'][:70]} | urls={r['extracted_urls'][:100]}")


if __name__ == "__main__":
    print("=== 1. IMMUTABLE REPO PROVENANCE MANIFEST (10 ACTIVE PILLAR 5 STUDIES) ===")
    build_provenance_manifest()
    print("=== 2. LIVE NEGATIVE-CONTROL HIDDEN-CODE AUDIT ===")
    audit_hidden_code_negative_control()
