"""
Extract exact published Methods + Results paragraphs (cohort N, exposed n, primary effect/metric,
MIMIC-IV version, study years) from NCBI PMC XML + local unpacked file tree for R1-R8 (plus NR-3 PMC12925864!).
"""
import os
import re
import time
import urllib.request
from pathlib import Path

OUT_DIR = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/replication_v2"
CLONE_DIR = OUT_DIR / "cloned_repos"

TARGETS = [
    ("R1", "PMC12075795", "Nat Commun 2025 — Corticosteroids in Sepsis TTE (surajraj99)"),
    ("R2", "PMC13635169", "Nat Commun 2026 — IV-to-Oral Antibiotic Switch (SAFEHR-data/ivos-model-public)"),
    ("R3", "PMC11607445", "npj Digit Med 2024 — OptAB Sepsis Antibiotic Selection (philippwendland/OptAB)"),
    ("R4", "PMC11790099", "PLOS Digit Health 2025 — Causal EHR Albumin/Hydrocortisone (soda-inria/causal_ehr_mimic)"),
    ("R5", "PMC11167871", "BMC Infect Dis 2024 — Sepsis P2Y12 + Aspirin PSM (simpleseasalt/sepsis_P2Y12)"),
    ("R6", "PMC13783654", "BMC Cardiovasc Disord 2026 — Early Albumin in HF TTE (shaou77/AlbinHF_tte)"),
    ("R7", "PMC12777454", "BMC Psychiatry 2025 — Antipsychotic Recommender MIMIC-IV+NWICU (maximinl/scz_med_recommender)"),
    ("R8", "PMC12646553", "JMIR Med Inform 2025 — Hypertension Med Recommender (zk0814/CSRec)"),
    ("NR3_audit", "PMC12925864", "J Intensive Med 2026 — Sepsis Corticosteroids eMAR-only w/ ear-drop bug (ajagesar)"),
]

lines = ["# Published Ground-Truth Benchmarks & Local Repo Inventories (R1–R8 + NR-3 Audit)\n"]

pmc_nums = [t[1].replace("PMC", "") for t in TARGETS]
u = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={','.join(pmc_nums)}&retmode=xml"
raw_xml = urllib.request.urlopen(u, timeout=45).read().decode("utf-8", errors="ignore")
arts_by_pmc = {}
for art in re.findall(r"<article\b.*?</article>", raw_xml, re.S):
    m = re.search(r'<article-id[^>]*pub-id-type=["\'](?:pmcid|pmc|pmc-uid)["\'][^>]*>(?:PMC)?(\d+)</article-id>', art, re.I)
    if m:
        arts_by_pmc[f"PMC{m.group(1)}"] = art

for rid, pmcid, desc in TARGETS:
    lines.append(f"\n---\n## {rid}: {pmcid} — {desc}\n")
    # Repo files
    folders = list(CLONE_DIR.glob(f"{pmcid}__*"))
    if folders:
        rel_files = sorted(str(p.relative_to(folders[0])).replace("\\", "/") for p in folders[0].rglob("*") if p.is_file())
        lines.append(f"- **Local Unpacked Dir**: `{folders[0]}` ({len(rel_files)} files)")
        lines.append(f"- **Files**: `{', '.join(rel_files[:35])}`" + (f" ... (+{len(rel_files)-35} more)" if len(rel_files) > 35 else ""))
    else:
        lines.append("- **Local Unpacked Dir**: NOT FOUND")

    art = arts_by_pmc.get(pmcid, "")
    if not art:
        lines.append("- **XML**: Missing")
        continue
    # Abstract
    m_abs = re.search(r"<abstract[^>]*>(.*?)</abstract>", art, re.I | re.S)
    abs_txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m_abs.group(1))).strip() if m_abs else ""
    lines.append(f"- **Published Abstract**: {abs_txt[:1500]}")

    # Extract key cohort/results snippets mentioning MIMIC-IV / NWICU / N= / OR / HR / AUROC
    plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", art))
    # Grab Methods & Results section leads
    for sec_pat, sec_lbl in [
        (r"<sec[^>]*>\s*<title[^>]*>[^<]*(?:Method|Material|Cohort|Data)[^<]*</title>(.*?)</sec>", "Methods Excerpt"),
        (r"<sec[^>]*>\s*<title[^>]*>[^<]*Result[^<]*</title>(.*?)</sec>", "Results Excerpt"),
    ]:
        ms = re.findall(sec_pat, art, re.I | re.S)
        if ms:
            txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", ms[0])).strip()[:1600]
            lines.append(f"- **{sec_lbl}**: {txt}")

out_path = OUT_DIR / "r1_to_r8_published_benchmarks.md"
out_path.write_text("\n".join(lines), encoding="utf-8")
print(f"Wrote {out_path.stat().st_size:,} bytes to {out_path}")
for rid, pmcid, _ in TARGETS:
    flds = list(CLONE_DIR.glob(f"{pmcid}__*"))
    print(f"  {rid:10s} {pmcid}: XML={'OK' if pmcid in arts_by_pmc else 'MISS'} | Dir={flds[0].name if flds else 'MISS'}")
