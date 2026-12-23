"""
Literature Audit v2.0 — Stage 4:
Compare Independent Coder #1 vs Independent Coder #2 (GPT-6.2-Sol) across all 100 verified
evidence packets, compute exact Cohen's kappa on every coded dimension, list all disagreements
for consensus adjudication, and output the final publication-ready summary tables.
"""
import os

import json, re
from pathlib import Path
import pandas as pd
from sklearn.metrics import cohen_kappa_score

OUT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/literature_v2"


def load_json_clean(p: Path):
    txt = p.read_text(encoding="utf-8").strip()
    if txt.startswith("```"):
        txt = re.sub(r"^```[a-zA-Z]*\s*", "", txt)
        txt = re.sub(r"\s*```$", "", txt)
    return json.loads(txt)


def main():
    c1 = pd.DataFrame(load_json_clean(OUT / "coder1_gemini_100.json"))
    c2 = pd.DataFrame(load_json_clean(OUT / "coder2_gpt62_b1.json") + load_json_clean(OUT / "coder2_gpt62_b2.json"))
    meta = pd.read_csv(OUT / "verified_100_complete.csv")

    df = meta.merge(
        c1.rename(columns={
            "confirmed_mimic4_drug_study": "c1_confirmed",
            "claimed_construct": "c1_construct",
            "table_named_in_text_or_supp": "c1_table",
            "author_code_table": "c1_code",
        })[["study_idx", "c1_confirmed", "c1_construct", "c1_table", "c1_code"]],
        on="study_idx",
    ).merge(
        c2.rename(columns={
            "confirmed_mimic4_drug_study": "c2_confirmed",
            "claimed_construct": "c2_construct",
            "table_named_in_text_or_supp": "c2_table",
            "author_code_table": "c2_code",
        })[["study_idx", "c2_confirmed", "c2_construct", "c2_table", "c2_code"]],
        on="study_idx",
    )

    print("=== DUAL-CODER AGREEMENT (N=100 FULL-TEXT EVIDENCE PACKETS) ===")
    kappas = {}
    for col_base in ["confirmed", "construct", "table", "code"]:
        s1 = df[f"c1_{col_base}"].astype(str)
        s2 = df[f"c2_{col_base}"].astype(str)
        raw_ag = float((s1 == s2).mean())
        kap = float(cohen_kappa_score(s1, s2))
        kappas[col_base] = {"raw_agreement_pct": round(100 * raw_ag, 2), "cohens_kappa": round(kap, 4)}
        print(f"  {col_base:10s}: raw agreement = {100*raw_ag:6.2f}%, Cohen's kappa = {kap:.4f}")

    # Binary table-reported agreement (named ANY table vs none_named)
    b1 = (df["c1_table"] != "none_named").astype(int)
    b2 = (df["c2_table"] != "none_named").astype(int)
    kappas["table_any_vs_none"] = {
        "raw_agreement_pct": round(100 * float((b1 == b2).mean()), 2),
        "cohens_kappa": round(float(cohen_kappa_score(b1, b2)), 4),
    }
    print(f"  {'any_vs_none':10s}: raw agreement = {kappas['table_any_vs_none']['raw_agreement_pct']:6.2f}%, Cohen's kappa = {kappas['table_any_vs_none']['cohens_kappa']:.4f}")

    # Binary eMAR agreement (text/supp OR author code)
    e1 = ((df["c1_table"] == "emar_named") | (df["c1_code"] == "emar_verified")).astype(int)
    e2 = ((df["c2_table"] == "emar_named") | (df["c2_code"] == "emar_verified")).astype(int)
    kappas["uses_emar_any"] = {
        "raw_agreement_pct": round(100 * float((e1 == e2).mean()), 2),
        "cohens_kappa": round(float(cohen_kappa_score(e1, e2)), 4),
    }
    print(f"  {'uses_emar':10s}: raw agreement = {kappas['uses_emar_any']['raw_agreement_pct']:6.2f}%, Cohen's kappa = {kappas['uses_emar_any']['cohens_kappa']:.4f}")

    # Print all disagreements on confirmed, table, or code!
    print("\n=== DISAGREEMENTS ON CONFIRMED / TABLE / CODE ===")
    dis = df[(df["c1_confirmed"] != df["c2_confirmed"]) | (df["c1_table"] != df["c2_table"]) | (df["c1_code"] != df["c2_code"])]
    for _, r in dis.iterrows():
        print(
            f"  #{int(r['study_idx']):03d} {r['pmcid']} ({r['journal']}): "
            f"conf=({r['c1_confirmed']}/{r['c2_confirmed']}) "
            f"tbl=({r['c1_table']} vs {r['c2_table']}) "
            f"code=({r['c1_code']} vs {r['c2_code']})"
        )

    # Summary counts among confirmed MIMIC-IV drug studies (using c1 & c2 both confirmed)
    conf = df[df["c1_confirmed"] & df["c2_confirmed"]].copy()
    print(f"\n=== FINAL DISTRIBUTIONS (N={len(conf)} BOTH-CONFIRMED MIMIC-IV MEDICATION STUDIES) ===")
    print("\nCoder 1 table_named_in_text_or_supp:")
    print(conf["c1_table"].value_counts().to_string())
    print("\nCoder 2 (GPT-6.2-Sol) table_named_in_text_or_supp:")
    print(conf["c2_table"].value_counts().to_string())
    print("\nCoder 2 (GPT-6.2-Sol) claimed_construct:")
    print(conf["c2_construct"].value_counts().to_string())
    print("\nCoder 2 (GPT-6.2-Sol) author_code_table:")
    print(conf["c2_code"].value_counts().to_string())

    # Stratified by supplement inspection completeness
    comp = conf[conf["supp_status"].isin(["supplement_downloaded_and_scanned", "no_supplement_declared"])]
    print(f"\n--- Completely inspected subset (0 missing supplements, n={len(comp)}) ---")
    print("Coder 2 table_named_in_text_or_supp:")
    print(comp["c2_table"].value_counts().to_string())

    df.to_csv(OUT / "dual_coded_100_full.csv", index=False)
    (OUT / "dual_coding_kappa_summary.json").write_text(json.dumps(kappas, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
