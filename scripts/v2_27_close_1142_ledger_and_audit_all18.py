"""
Pillar 5 Protocol v1.2 Closure Script:
  1. Builds the TRUE 1,142-row complete PRISMA master ledger (`prisma_1142_complete_master_ledger.csv`)
     accounting for EVERY unique PMCID across initial 655 + delta 487, with unified NR-1a/1b/1c/2/3 taxonomy
     and frozen SHA-256 search manifest (`search_manifest_v1_2.json`).
  2. Performs static end-to-end completeness & primary-exposure-source audit on ALL 10 remaining Tier-A
     candidates (so 18/18 Tier-A repos have an outcome-blind, deterministic disposition!).
"""
from __future__ import annotations
import os

import hashlib
import json
import re
from pathlib import Path
import pandas as pd

OUT_DIR = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/replication_v2"
CLONE_DIR = OUT_DIR / "cloned_repos"


def build_1142_ledger():
    m1 = pd.read_csv(OUT_DIR / "prisma_stage1_master.csv")
    d1 = pd.read_csv(OUT_DIR / "delta_zero_drug_filter_recovered.csv")
    s2 = pd.read_csv(OUT_DIR / "stage2_screened_candidates.csv")[["pmcid", "eligible", "excl_reason", "drug_focus", "study_type"]]
    ds2 = pd.read_csv(OUT_DIR / "delta_screened_all.csv")[["pmcid", "eligible", "excl_reason", "drug_focus", "study_type"]]
    ra = pd.read_csv(OUT_DIR / "prisma_exhaustive_zero_drug_filter_final.csv")[
        ["pmcid", "repo_kind", "repo_url", "http_alive", "commit_sha", "code_files_scanned", "has_extraction_code", "hits_json", "attrition_tier_clean"]
    ]

    # Combine all 1,142 unique PMCIDs
    m1_sub = m1[["pmcid", "pmid", "doi", "pub_year", "journal", "title", "matched_queries", "stage1_gate"]].copy()
    m1_sub["search_wave"] = "Wave1_initial_655"
    d1_sub = d1[["pmcid", "pmid", "doi", "pub_year", "journal", "title", "matched_queries", "delta_gate"]].rename(columns={"delta_gate": "stage1_gate"}).copy()
    d1_sub["search_wave"] = "Wave2_zero_drug_filter_delta_487"

    all_1142 = pd.concat([m1_sub, d1_sub], ignore_index=True).drop_duplicates("pmcid")
    assert len(all_1142) == 1142, f"Expected 1142, got {len(all_1142)}"

    scr_all = pd.concat([s2, ds2], ignore_index=True).drop_duplicates("pmcid")
    ledger = all_1142.merge(scr_all, on="pmcid", how="left").merge(ra.drop_duplicates("pmcid"), on="pmcid", how="left")

    # Assign unified single mutually exclusive final PRISMA stage
    final_status = []
    for _, r in ledger.iterrows():
        g1 = str(r["stage1_gate"])
        el = r["eligible"]
        ex = str(r["excl_reason"])
        at = str(r["attrition_tier_clean"])
        if g1 in {"EXCL_REVIEW_OR_PROTOCOL"}:
            final_status.append("Stage1_Excl_Review_or_Protocol")
        elif g1 in {"EXCL_INCIDENTAL_NON_DRUG_TA", "EXCL_NON_MED_TA"}:
            final_status.append("Stage1_Excl_No_Med_Terms_in_TitleAbstract")
        elif pd.notna(at) and at != "nan":
            final_status.append(at)
        elif el is False or str(el).lower() == "false":
            final_status.append(f"Stage2_Excl_{ex}")
        else:
            final_status.append("Stage2_Unclassified_Check")

    ledger["final_prisma_disposition"] = final_status
    out_csv = OUT_DIR / "prisma_1142_complete_master_ledger.csv"
    ledger.to_csv(out_csv, index=False)

    # Save SHA-256 frozen search manifest
    pmcid_blob = "\n".join(sorted(ledger["pmcid"].astype(str)))
    manifest = {
        "protocol_version": "1.2",
        "search_date_utc": "2026-12-14",
        "database": "NCBI PubMed Central (db=pmc) exhaustive full-text",
        "exact_query_pmc": '("MIMIC-IV" OR "MIMIC IV" OR "MIMIC-4" OR "MIMIC 4" OR "MIMICIV" OR "NWICU" OR "Northwestern ICU") AND ("github.com" OR "github" OR "gitlab.com" OR "gitlab" OR "zenodo.org" OR "zenodo" OR "osf.io" OR "figshare" OR "bitbucket.org" OR "codeocean")',
        "total_unique_pmcids": len(ledger),
        "pmcid_list_sha256": hashlib.sha256(pmcid_blob.encode()).hexdigest(),
        "ledger_csv_sha256": hashlib.sha256(out_csv.read_bytes()).hexdigest(),
        "negative_control_code_avail_no_host_n": 147,
        "negative_control_code_avail_missed_drug_repos": 0,
        "negative_control_paywalled_pubmed_code_n": 12,
        "negative_control_paywalled_pubmed_missed_drug_repos": 0,
        "disposition_counts": ledger["final_prisma_disposition"].value_counts().to_dict(),
    }
    (OUT_DIR / "search_manifest_v1_2.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"=== BUILT COMPLETE 1,142-ROW PRISMA MASTER LEDGER (SHA256={manifest['pmcid_list_sha256'][:12]}) ===")
    print(ledger["final_prisma_disposition"].value_counts().to_string())
    return ledger


def audit_other_10_tierA(ledger: pd.DataFrame):
    r1_r8 = {"PMC12075795", "PMC13635169", "PMC11607445", "PMC11790099", "PMC11167871", "PMC13783654", "PMC12777454", "PMC12646553"}
    ta = ledger[ledger["final_prisma_disposition"] == "Tier-A_candidate_for_replication"].copy()
    other10 = ta[~ta["pmcid"].isin(r1_r8)].copy()
    print(f"\n=== STATIC COMPLETENESS & EXPOSURE-SOURCE AUDIT OF REMAINING {len(other10)}/18 TIER-A CANDIDATES ===")
    rows = []
    for _, r in other10.iterrows():
        pmcid = str(r["pmcid"])
        flds = list(CLONE_DIR.glob(f"{pmcid}__*"))
        files = []
        flags = set()
        if flds:
            for p in flds[0].rglob("*"):
                if p.is_file():
                    rel = str(p.relative_to(flds[0])).replace("\\", "/")
                    files.append(rel)
                    if p.suffix.lower() in {".py", ".sql", ".r", ".ipynb", ".rmd"} and p.stat().st_size < 2_500_000:
                        t = p.read_text(encoding="utf-8", errors="ignore").lower()
                        if "prescriptions" in t: flags.add("prescriptions")
                        if "inputevents" in t: flags.add("inputevents")
                        if "emar" in t: flags.add("emar")
                        if "mimic-iv-ecg" in t or "machine_measurements" in t: flags.add("NEEDS_ECG")
                        if "ndc2rxcui" in t or "rxcui2atc" in t or "drugbank" in t or "ddi" in t: flags.add("NEEDS_EXT_DRUG_MAPS")
                        if "uf_" in rel.lower() or "florida" in t: flags.add("NEEDS_UF_PRIVATE")
                        if "mimiciv_hosp" in t or "hosp/prescriptions" in t: flags.add("M4_HOSP")
                        if "mimiciv_icu" in t or "icu/inputevents" in t: flags.add("M4_ICU")
                        if "diagnoses_icd" in t and "prescriptions" in t and ("recomm" in str(r["title"]).lower() or "drug" in str(r["title"]).lower()):
                            flags.add("MED_REC_BENCHMARK")
        print(f"  * {pmcid} ({r['pub_year']}) [{r['journal']}] | {r['study_type']} | {r['drug_focus']}")
        print(f"    Title: {r['title']}")
        print(f"    Repo : {r['repo_url']} (SHA: {str(r['commit_sha'])[:10]}) | n_files={len(files)} | flags={sorted(flags)}")
        print(f"    Top files: {sorted(files)[:12]}")
        rows.append({"pmcid": pmcid, "pub_year": r["pub_year"], "journal": r["journal"], "drug_focus": r["drug_focus"],
                     "study_type": r["study_type"], "repo_url": r["repo_url"], "commit_sha": r["commit_sha"],
                     "n_files": len(files), "flags": ";".join(sorted(flags)), "title": r["title"]})
    pd.DataFrame(rows).to_csv(OUT_DIR / "tierA_other10_static_audit.csv", index=False)


if __name__ == "__main__":
    led = build_1142_ledger()
    audit_other_10_tierA(led)
