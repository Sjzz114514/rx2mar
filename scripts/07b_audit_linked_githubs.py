"""Inspect all public GitHub repos linked inside the N=100 audited PMC papers to check
whether 'Table_Unreported' papers secretly used eMAR in their code."""
import json, re, time, urllib.request
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
df = pd.read_csv(ROOT / "outputs" / "tables" / "table_literature_audit_100.csv")
HEADERS = {"User-Agent": "rx2mar-audit/0.1"}

def get(u):
    return urllib.request.urlopen(urllib.request.Request(u, headers=HEADERS), timeout=10).read().decode("utf-8", errors="ignore")

linked = df[df["github_urls"].fillna("").str.len() > 0].copy()
print(f"Auditing GitHub repos linked by {len(linked)}/100 sampled PMC papers:", flush=True)
rows = []
for _, r in linked.iterrows():
    urls = [u.strip().rstrip(".,;)") for u in str(r["github_urls"]).split(";") if "github.com/" in u]
    for u in urls:
        m = re.search(r"github\.com/([a-zA-Z0-9_.-]+/[a-zA-Z0-9_.-]+)", u)
        if not m:
            continue
        repo = m.group(1).removesuffix(".git")
        if repo.lower() in ("mit-lcp/mimic-code",):
            rows.append({"pmcid": r["pmcid"], "main_cat": r["category"], "repo": repo, "status": "MIT-LCP/mimic-code (0 eMAR)", "code_rx": True, "code_emar": False})
            print(f"  {r['pmcid']} ({r['category']:20s}) -> {repo} [official mimic-code, 0 eMAR]", flush=True)
            continue
        try:
            meta = json.loads(get(f"https://api.github.com/repos/{repo}"))
            br = meta.get("default_branch", "main")
            tree = json.loads(get(f"https://api.github.com/repos/{repo}/git/trees/{br}?recursive=1"))
            code_files = [x["path"] for x in tree.get("tree", []) if x["path"].endswith((".sql", ".py", ".R", ".r", ".ipynb", ".md"))][:25]
            blob = ""
            for cf in code_files[:12]:
                try:
                    blob += "\n" + get(f"https://raw.githubusercontent.com/{repo}/{br}/{cf}")[:20000]
                except Exception:
                    pass
            low = blob.lower()
            c_rx = "prescriptions" in low
            c_em = bool(re.search(r"\bemar\b", low))
            c_inp = "inputevents" in low
            rows.append({"pmcid": r["pmcid"], "main_cat": r["category"], "repo": repo, "status": f"ok ({len(code_files)} files)", "code_rx": c_rx, "code_emar": c_em, "code_inp": c_inp})
            print(f"  {r['pmcid']} ({r['category']:20s}) -> {repo:38s} | rx={c_rx} emar={c_em} inp={c_inp}", flush=True)
        except Exception as e:
            rows.append({"pmcid": r["pmcid"], "main_cat": r["category"], "repo": repo, "status": f"err: {str(e)[:40]}", "code_rx": None, "code_emar": None})
            print(f"  {r['pmcid']} ({r['category']:20s}) -> {repo:38s} | ERR: {str(e)[:45]}", flush=True)
        time.sleep(0.3)

out = pd.DataFrame(rows)
out.to_csv(ROOT / "outputs" / "tables" / "table_literature_linked_githubs.csv", index=False)
print("\nLinked GitHub summary: total links=", len(out), "| uses eMAR=", int(out["code_emar"].fillna(False).sum()), flush=True)
