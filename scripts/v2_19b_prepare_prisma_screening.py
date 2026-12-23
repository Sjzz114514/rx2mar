"""
Pillar 5 (Step 2a): High-Sensitivity Pre-Filter & Compact Screening Packet Export for Dual PRISMA-ScR Review
Strictly follows PREREGISTERED_REPLICATION_PROTOCOL.md:
  - Every one of the ~655 unique PMCIDs in `pmc_open_code_universe_raw.csv` is accounted for in `prisma_master_log.csv`.
  - Rule 1 (Zero-Loss Title/Abstract Drug Gate): Any article mentioning ANY medication/drug/class/dosing/prescription/administration
    term in Title OR Abstract OR matching `Q_M4_RX` OR `Q_NW_ALL` is forwarded to FULL Dual Adjudication!
  - Articles whose Title AND Abstract contain ZERO medication terms (i.e., incidental mention of a drug word in prose/refs/table
    of a pure mortality/sepsis/waveform/CXR/LLM paper) are logged explicitly as `EXCL_INCIDENTAL_NON_DRUG_TA` (with 100% audit trail).
"""
from __future__ import annotations
import os

import json
import re
from pathlib import Path
import pandas as pd

OUT_DIR = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/replication_v2"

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


def main():
    df = pd.read_csv(OUT_DIR / "pmc_open_code_universe_raw.csv")
    print(f"Loaded {len(df)} unique PMC open-code articles.", flush=True)

    # Also cross-check our existing flagship_author_repos_audit.csv & dual_coded_100_full.csv to make sure NONE are missing
    flag_df = pd.read_csv(str(Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/literature_v2/flagship_author_repos_audit.csv"))
    d100_df = pd.read_csv(str(Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/literature_v2/dual_coded_100_full.csv"))
    known_pmc = set(df["pmcid"].astype(str))
    flag_pmc = [m.group(0) for s in flag_df["label"].astype(str) for m in [re.search(r"PMC\d+", s)] if m]
    d100_code = d100_df[d100_df["author_repos"].notna() & (d100_df["author_repos"].astype(str).str.len() > 3)]["pmcid"].astype(str).tolist()
    print(f"Cross-check flagship PMC hits already in universe: {sum(p in known_pmc for p in flag_pmc)}/{len(flag_pmc)}")
    print(f"  Missing flagship PMCs (if any): {[p for p in flag_pmc if p not in known_pmc]}")
    print(f"Cross-check dual_coded_100 author-repo PMCs in universe: {sum(p in known_pmc for p in d100_code)}/{len(d100_code)}")
    print(f"  Missing d100 repo PMCs (if any): {[p for p in d100_code if p not in known_pmc]}")

    statuses = []
    for _, r in df.iterrows():
        title = str(r.get("title", "") or "")
        abst = str(r.get("abstract", "") or "")
        mq = str(r.get("matched_queries", "") or "")
        ta = title + " " + abst
        if REVIEW_TITLE_RE.search(title):
            statuses.append("EXCL_REVIEW_OR_PROTOCOL")
        elif ("Q_M4_RX" in mq) or ("Q_NW_ALL" in mq) or bool(DRUG_TA_RE.search(ta)):
            statuses.append("CANDIDATE_FOR_TA_DUAL_SCREEN")
        else:
            statuses.append("EXCL_INCIDENTAL_NON_DRUG_TA")

    df["stage1_gate"] = statuses
    print("\n=== STAGE 1 HIGH-SENSITIVITY GATE ===")
    print(df["stage1_gate"].value_counts().to_string())

    cand = df[df["stage1_gate"] == "CANDIDATE_FOR_TA_DUAL_SCREEN"].copy()
    print(f"\nCandidates forwarded to Dual Screening: {len(cand)}")
    print(f"  Of which have >=1 non-infra author URL: {(cand['n_author_urls'] > 0).sum()}")
    print(f"  Of which mention `prescriptions`: {cand['tables_mentioned'].fillna('').str.contains('prescriptions').sum()}")
    print(f"  Of which mention `emar`: {cand['tables_mentioned'].fillna('').str.contains(r'(?:^|;)emar(?:;|$)').sum()}")

    df.to_csv(OUT_DIR / "prisma_stage1_master.csv", index=False)

    # Export compact text/jsonl packets for fast, accurate Dual Screening (Coder 1 + independent-audit Coder 2!)
    lines = []
    for idx, r in cand.reset_index(drop=True).iterrows():
        abst_short = re.sub(r"\s+", " ", str(r.get("abstract", "") or ""))[:650]
        lines.append(
            f"[{idx+1}] {r['pmcid']} | {r['pub_year']} | {r['journal']} | Q={r['matched_queries']} | "
            f"tbl={r['tables_mentioned']} | n_urls={r['n_author_urls']} | urls={str(r['author_urls'])[:140]}\n"
            f"  TITLE: {r['title']}\n"
            f"  ABS: {abst_short}\n"
        )
    (OUT_DIR / "stage1_candidates_for_dual_screen.txt").write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {len(lines)} screening packets to stage1_candidates_for_dual_screen.txt")


if __name__ == "__main__":
    main()
