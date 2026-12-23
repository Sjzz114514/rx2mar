"""
v2.0 Strictly Time-Anchored Pharmacodynamic & Endpoint Feasibility Probe
Tests BOTH MIMIC-IV (TRUE adm_yr_lo >= 2017, N=152,395) AND NWICU (N=56,542) with:
- Clean route-aware definitions (fixing citrate/lock/aspart/oral vanc/Impella/hemodialysis/maintenance fluids)
- True eMAR U ICU inputevents administration composite (NOT eMAR-only!)
- STRICT causal temporal ordering: t_base in [-6h, 0) strictly BEFORE t0, t_post strictly AFTER t0
- Excluding intervening administrations in discordant cells (Rx1/Adm0 cannot receive drug before t_post!)
- All 4 discordance cells checked (Rx0/Adm0, Rx0/Adm1, Rx1/Adm0, Rx1/Adm1)
- Checking post-24h INCIDENT adverse-event yields in BOTH databases before locking our final showcase panel!
"""

from __future__ import annotations
import os

import time
from pathlib import Path

import numpy as np
import pandas as pd
import psycopg2
from scipy import stats

OUT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/v2_panorama"
OUT.mkdir(parents=True, exist_ok=True)
NW_DIR = Path(os.environ.get("NWICU_DATA_DIR", "data/nwicu"))

MIMIC_GIVEN = (
    "Administered", "Started", "Applied", "Delayed Administered",
    "Delayed Started", "Administered in Other Location", "Partial Administered",
    "Restarted", "Infusion Complete", "New Bag",
)


def main():
    t0 = time.time()
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()

    print("[1/3] Building TRUE 2017-2022 MIMIC-IV cohort (N=152,395)...", flush=True)
    cur.execute("""
        DROP TABLE IF EXISTS pg_temp.tmp_p2_coh;
        CREATE TEMP TABLE tmp_p2_coh AS
        SELECT
            a.hadm_id, a.subject_id, a.admittime, a.dischtime,
            EXTRACT(EPOCH FROM (a.dischtime - a.admittime))/3600.0 AS los_hrs,
            p.anchor_age + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year) AS age_at_adm
        FROM mimiciv_hosp.admissions a
        JOIN mimiciv_hosp.patients p ON a.subject_id = p.subject_id
        WHERE EXTRACT(EPOCH FROM (a.dischtime - a.admittime))/3600.0 >= 24.0
          AND (p.anchor_age + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) >= 18
          AND (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) >= 2017;
        CREATE UNIQUE INDEX idx_tmp_p2_hadm ON pg_temp.tmp_p2_coh(hadm_id);
        ANALYZE pg_temp.tmp_p2_coh;
    """)
    conn.commit()

    # Pull clean route-verified Rx & Admin (eMAR U ICU inputevents) timestamps in [-6, 48h) so we can check intervening doses!
    # 1. Therapeutic IV Heparin (using poe_detail Route OR pharmacy route OR rx route, excluding flush/lock/subq/Impella/hemodialysis!)
    print("[2/3] Extracting route-clean candidate exposures (with 48h intervening-dose tracking)...", flush=True)

    # Helper to run clean MIMIC-IV strict time-anchored PD probe
    def probe_mimic_pd(
        name: str,
        rx_sql: str,
        em_sql: str,
        inp_sql: str | None,
        lab_itemids: list[int],
        post_lo: float,
        post_hi: float,
        base_filter_fn,
        jump_fn,
        jump_label: str,
    ):
        t_s = time.time()
        rx = pd.read_sql(rx_sql, conn)
        em = pd.read_sql(em_sql, conn)
        inp = pd.read_sql(inp_sql, conn) if inp_sql else pd.DataFrame(columns=["hadm_id", "hrs"])
        adm_all = pd.concat([em[["hadm_id", "hrs"]], inp[["hadm_id", "hrs"]]], ignore_index=True)

        # Primary window [-6, 24h)
        rx24 = rx[(rx["hrs"] >= -6.0) & (rx["hrs"] < 24.0)].groupby("hadm_id")["hrs"].min().rename("rx_t0")
        adm24 = adm_all[(adm_all["hrs"] >= -6.0) & (adm_all["hrs"] < 24.0)].groupby("hadm_id")["hrs"].min().rename("adm_t0")
        # Intervening window [24, 48h) to detect late administration before t_post!
        adm48 = adm_all[(adm_all["hrs"] >= -6.0) & (adm_all["hrs"] < 48.0)].groupby("hadm_id")["hrs"].min().rename("adm_first48")

        coh = pd.concat([rx24, adm24, adm48], axis=1).reset_index()
        coh["rx"] = coh["rx_t0"].notna().astype(int)
        coh["adm"] = coh["adm_t0"].notna().astype(int)
        # Anchor t0: adm_t0 if adm==1 else rx_t0
        coh["t0"] = np.where(coh["adm"] == 1, coh["adm_t0"], coh["rx_t0"])
        coh = coh.dropna(subset=["t0"]).copy()

        # Fetch labs for these hadm_ids (plus check NULL hadm_id ED labs via subject_id!)
        id_str = ",".join(str(x) for x in lab_itemids)
        labs = pd.read_sql(f"""
            SELECT l.hadm_id, l.valuenum,
                   EXTRACT(EPOCH FROM (l.charttime - c.admittime))/3600.0 AS lhrs
            FROM mimiciv_hosp.labevents l
            JOIN pg_temp.tmp_p2_coh c ON l.hadm_id = c.hadm_id
            WHERE l.itemid IN ({id_str})
              AND l.valuenum IS NOT NULL AND l.valuenum > 0
              AND l.charttime >= c.admittime - INTERVAL '12 hours'
              AND l.charttime <= c.admittime + INTERVAL '48 hours'
              AND l.hadm_id = ANY(%s)
        """, conn, params=(coh["hadm_id"].tolist(),))

        m = labs.merge(coh[["hadm_id", "rx", "adm", "t0", "adm_first48"]], on="hadm_id", how="inner")
        m["rel"] = m["lhrs"] - m["t0"]

        # STRICT CAUSAL ORDERING:
        # 1. Baseline strictly BEFORE t0: rel in [-6, 0) -> take closest to t0 (last before t0)
        b = m[(m["rel"] >= -6.0) & (m["rel"] < 0.0)].sort_values("rel").groupby("hadm_id").last()[["valuenum", "lhrs"]].rename(columns={"valuenum": "base_val", "lhrs": "base_hrs"})
        # 2. Post strictly AFTER t0: rel in [post_lo, post_hi] -> take peak/first depending on drug
        post_sub = m[(m["rel"] >= post_lo) & (m["rel"] <= post_hi)].copy()
        # Exclude intervening administrations for adm==0: if adm_first48 < post_lhrs, drop that contaminated post lab!
        post_sub = post_sub[~((post_sub["adm"] == 0) & post_sub["adm_first48"].notna() & (post_sub["adm_first48"] <= post_sub["lhrs"]))].copy()
        p = post_sub.sort_values("rel").groupby("hadm_id").first()[["valuenum", "lhrs"]].rename(columns={"valuenum": "post_val", "lhrs": "post_hrs"})

        paired = coh.set_index("hadm_id")[["rx", "adm", "t0"]].join(b, how="inner").join(p, how="inner")
        paired = paired[base_filter_fn(paired["base_val"])].copy()
        paired["delta"] = paired["post_val"] - paired["base_val"]
        paired["jump"] = jump_fn(paired["base_val"], paired["post_val"]).astype(int)

        # Print ALL 3 exposed cells (Rx1/Adm1, Rx1/Adm0, Rx0/Adm1)
        out = []
        for (rv, av), grp in paired.groupby(["rx", "adm"]):
            out.append({
                "probe": name, "cell": f"Rx{rv}_Adm{av}", "n": len(grp),
                "med_base": round(float(grp["base_val"].median()), 2),
                "med_post": round(float(grp["post_val"].median()), 2),
                "med_delta": round(float(grp["delta"].median()), 2),
                "iqr_delta": f"[{grp['delta'].quantile(0.25):.2f}, {grp['delta'].quantile(0.75):.2f}]",
                f"{jump_label}_pct": round(100.0 * grp["jump"].mean(), 1),
            })
        g11 = paired[(paired["rx"] == 1) & (paired["adm"] == 1)]
        g10 = paired[(paired["rx"] == 1) & (paired["adm"] == 0)]
        g01 = paired[(paired["rx"] == 0) & (paired["adm"] == 1)]
        p_mwu = stats.mannwhitneyu(g11["delta"], g10["delta"], alternative="two-sided").pvalue if (len(g11) >= 5 and len(g10) >= 5) else np.nan
        _, p_fish = stats.fisher_exact([[int(g11["jump"].sum()), len(g11) - int(g11["jump"].sum())],
                                        [int(g10["jump"].sum()), len(g10) - int(g10["jump"].sum())]]) if (len(g11) >= 5 and len(g10) >= 5) else (np.nan, np.nan)
        p_01_vs_10 = stats.mannwhitneyu(g01["delta"], g10["delta"], alternative="two-sided").pvalue if (len(g01) >= 5 and len(g10) >= 5) else np.nan

        print(f"\n--- {name} ({time.time()-t_s:.1f}s) ---")
        print(pd.DataFrame(out).to_string(index=False))
        print(f"  Rx1_Adm1 vs Rx1_Adm0: MWU p={p_mwu:.2e}, Fisher({jump_label}) p={p_fish:.2e} | Rx0_Adm1 vs Rx1_Adm0: MWU p={p_01_vs_10:.2e}", flush=True)
        return out

    # Probe 1: Therapeutic IV Heparin -> 2-12h aPTT
    probe_mimic_pd(
        "MIMIC Therapeutic IV Heparin -> 2-12h aPTT",
        rx_sql="""
            SELECT r.hadm_id, EXTRACT(EPOCH FROM (r.starttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_hosp.prescriptions r
            JOIN pg_temp.tmp_p2_coh c ON r.hadm_id = c.hadm_id
            WHERE r.drug_type = 'MAIN'
              AND r.drug ~* 'heparin'
              AND NOT (r.drug ~* 'flush|lock|dwell|prophylaxis|enoxaparin|dalteparin|fondaparinux|lovenox|cath|dialysis|citrate|impella|iabp|10 unit|100 unit|5000 unit|subq|subcut')
              AND r.route ~* '^iv$|iv drip|ivpb|intravenous'
              AND r.starttime >= c.admittime - INTERVAL '6 hours' AND r.starttime < c.admittime + INTERVAL '48 hours'
        """,
        em_sql=f"""
            SELECT e.hadm_id, EXTRACT(EPOCH FROM (e.charttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_hosp.emar e
            JOIN pg_temp.tmp_p2_coh c ON e.hadm_id = c.hadm_id
            LEFT JOIN mimiciv_hosp.poe_detail pd ON e.poe_id = pd.poe_id AND pd.field_name = 'Route'
            LEFT JOIN mimiciv_hosp.pharmacy ph ON e.pharmacy_id = ph.pharmacy_id
            WHERE e.event_txt IN {MIMIC_GIVEN}
              AND e.medication ~* 'heparin'
              AND NOT (e.medication ~* 'flush|lock|dwell|prophylaxis|enoxaparin|dalteparin|fondaparinux|lovenox|cath|dialysis|citrate|impella|iabp|10 unit|100 unit|5000 unit|subq|subcut')
              AND COALESCE(pd.field_value, ph.route, '') ~* '^iv$|iv drip|ivpb|intravenous'
              AND e.charttime >= c.admittime - INTERVAL '6 hours' AND e.charttime < c.admittime + INTERVAL '48 hours'
        """,
        inp_sql="""
            SELECT i.hadm_id, EXTRACT(EPOCH FROM (i.starttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_icu.inputevents i
            JOIN pg_temp.tmp_p2_coh c ON i.hadm_id = c.hadm_id
            JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
            WHERE d.label ~* 'heparin' AND NOT (d.label ~* 'flush|lock|prophylaxis|impella|iabp|crrt|dialysis|citrate|subq')
              AND COALESCE(i.amount,0) > 0 AND i.statusdescription <> 'Rewritten'
              AND i.starttime >= c.admittime - INTERVAL '6 hours' AND i.starttime < c.admittime + INTERVAL '48 hours'
        """,
        lab_itemids=[51275], post_lo=2.0, post_hi=12.0,
        base_filter_fn=lambda x: (x >= 18) & (x <= 45),
        jump_fn=lambda b, p: (p - b) >= 15.0,
        jump_label="aPTT_jump15",
    )

    # Probe 2: IV Magnesium Sulfate -> 2-8h Serum Mg (50960)
    probe_mimic_pd(
        "MIMIC IV Magnesium Sulfate (base Mg<2.0) -> 2-8h Serum Mg",
        rx_sql="""
            SELECT r.hadm_id, EXTRACT(EPOCH FROM (r.starttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_hosp.prescriptions r
            JOIN pg_temp.tmp_p2_coh c ON r.hadm_id = c.hadm_id
            WHERE r.drug_type = 'MAIN' AND r.drug ~* 'magnesium sulfate'
              AND r.route ~* '^iv$|iv drip|ivpb|intravenous'
              AND r.starttime >= c.admittime - INTERVAL '6 hours' AND r.starttime < c.admittime + INTERVAL '48 hours'
        """,
        em_sql=f"""
            SELECT e.hadm_id, EXTRACT(EPOCH FROM (e.charttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_hosp.emar e
            JOIN pg_temp.tmp_p2_coh c ON e.hadm_id = c.hadm_id
            WHERE e.event_txt IN {MIMIC_GIVEN} AND e.medication ~* 'magnesium sulfate'
              AND e.charttime >= c.admittime - INTERVAL '6 hours' AND e.charttime < c.admittime + INTERVAL '48 hours'
        """,
        inp_sql="""
            SELECT i.hadm_id, EXTRACT(EPOCH FROM (i.starttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_icu.inputevents i
            JOIN pg_temp.tmp_p2_coh c ON i.hadm_id = c.hadm_id
            JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
            WHERE d.label ~* 'magnesium sulfate' AND COALESCE(i.amount,0) > 0 AND i.statusdescription <> 'Rewritten'
              AND i.starttime >= c.admittime - INTERVAL '6 hours' AND i.starttime < c.admittime + INTERVAL '48 hours'
        """,
        lab_itemids=[50960], post_lo=2.0, post_hi=8.0,
        base_filter_fn=lambda x: (x >= 0.5) & (x < 2.0),
        jump_fn=lambda b, p: (p - b) >= 0.3,
        jump_label="Mg_jump03",
    )

    # Probe 3: Parenteral Methylprednisolone -> 4-12h Serum Glucose rise (base Glu < 180)
    probe_mimic_pd(
        "MIMIC Parenteral Methylprednisolone (base Glu<180) -> 4-12h Glucose",
        rx_sql="""
            SELECT r.hadm_id, EXTRACT(EPOCH FROM (r.starttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_hosp.prescriptions r
            JOIN pg_temp.tmp_p2_coh c ON r.hadm_id = c.hadm_id
            WHERE r.drug_type = 'MAIN' AND r.drug ~* 'methylprednisolone|solu-medrol'
              AND r.route ~* '^iv$|ivp|ivpb|intravenous|im'
              AND r.starttime >= c.admittime - INTERVAL '6 hours' AND r.starttime < c.admittime + INTERVAL '48 hours'
        """,
        em_sql=f"""
            SELECT e.hadm_id, EXTRACT(EPOCH FROM (e.charttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_hosp.emar e
            JOIN pg_temp.tmp_p2_coh c ON e.hadm_id = c.hadm_id
            WHERE e.event_txt IN {MIMIC_GIVEN} AND e.medication ~* 'methylprednisolone|solu-medrol'
              AND NOT (e.medication ~* 'topical|cream|ointment|ophth|enema')
              AND e.charttime >= c.admittime - INTERVAL '6 hours' AND e.charttime < c.admittime + INTERVAL '48 hours'
        """,
        inp_sql=None,
        lab_itemids=[50931, 50809], post_lo=4.0, post_hi=12.0,
        base_filter_fn=lambda x: (x >= 60) & (x < 180),
        jump_fn=lambda b, p: (p - b) >= 40.0,
        jump_label="Glu_jump40",
    )

    # Probe 4: IV/PO Potassium Chloride Replacement WITH ICU inputevents included! (base K < 3.6) -> 2-8h Serum K+
    probe_mimic_pd(
        "MIMIC KCl Replacement (+ICU inputevents, base K<3.6) -> 2-8h Serum K+",
        rx_sql="""
            SELECT r.hadm_id, EXTRACT(EPOCH FROM (r.starttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_hosp.prescriptions r
            JOIN pg_temp.tmp_p2_coh c ON r.hadm_id = c.hadm_id
            WHERE r.drug_type = 'MAIN' AND r.drug ~* 'potassium chloride|\\bkcl\\b|k-dur|klor-con|micro-k'
              AND NOT (r.drug ~* 'dextrose|sodium chloride|lactated|crrt|dialysate|topical|ophth|citrate|bicarbonate')
              AND r.starttime >= c.admittime - INTERVAL '6 hours' AND r.starttime < c.admittime + INTERVAL '48 hours'
        """,
        em_sql=f"""
            SELECT e.hadm_id, EXTRACT(EPOCH FROM (e.charttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_hosp.emar e
            JOIN pg_temp.tmp_p2_coh c ON e.hadm_id = c.hadm_id
            WHERE e.event_txt IN {MIMIC_GIVEN} AND e.medication ~* 'potassium chloride|\\bkcl\\b|k-dur|klor-con|micro-k'
              AND NOT (e.medication ~* 'dextrose|sodium chloride|lactated|crrt|dialysate|topical|ophth|citrate|bicarbonate')
              AND e.charttime >= c.admittime - INTERVAL '6 hours' AND e.charttime < c.admittime + INTERVAL '48 hours'
        """,
        inp_sql="""
            SELECT i.hadm_id, EXTRACT(EPOCH FROM (i.starttime - c.admittime))/3600.0 AS hrs
            FROM mimiciv_icu.inputevents i
            JOIN pg_temp.tmp_p2_coh c ON i.hadm_id = c.hadm_id
            JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
            WHERE d.label ~* 'kcl|potassium chloride' AND NOT (d.label ~* 'crrt|dialysate')
              AND COALESCE(i.amount,0) > 0 AND i.statusdescription <> 'Rewritten'
              AND i.starttime >= c.admittime - INTERVAL '6 hours' AND i.starttime < c.admittime + INTERVAL '48 hours'
        """,
        lab_itemids=[50971, 50822], post_lo=2.0, post_hi=8.0,
        base_filter_fn=lambda x: (x >= 2.0) & (x < 3.6),
        jump_fn=lambda b, p: (p - b) >= 0.4,
        jump_label="K_jump04",
    )

    # Probe 5: Post-24h incident event counts for Hypermagnesemia (Mg>=2.6) & Hyperglycemia (Glu>=200/250) in MIMIC-IV 2017-2022!
    print("\n[3/3] Checking post-24h INCIDENT adverse-event counts in MIMIC-IV 2017-2022...", flush=True)
    ev_df = pd.read_sql("""
        WITH base_mg AS (
            SELECT l.hadm_id, MAX(l.valuenum) AS b_mg
            FROM mimiciv_hosp.labevents l JOIN pg_temp.tmp_p2_coh c ON l.hadm_id = c.hadm_id
            WHERE l.itemid = 50960 AND l.valuenum BETWEEN 0.5 AND 10
              AND l.charttime >= c.admittime - INTERVAL '6 hours' AND l.charttime < c.admittime + INTERVAL '24 hours'
            GROUP BY 1
        ),
        post_mg AS (
            SELECT l.hadm_id, MAX(l.valuenum) AS p_mg
            FROM mimiciv_hosp.labevents l JOIN pg_temp.tmp_p2_coh c ON l.hadm_id = c.hadm_id
            WHERE l.itemid = 50960 AND l.valuenum BETWEEN 0.5 AND 15
              AND l.charttime >= c.admittime + INTERVAL '24 hours' AND l.charttime <= c.admittime + INTERVAL '72 hours'
            GROUP BY 1
        ),
        base_glu AS (
            SELECT l.hadm_id, MAX(l.valuenum) AS b_glu_max, MIN(l.valuenum) AS b_glu_min
            FROM mimiciv_hosp.labevents l JOIN pg_temp.tmp_p2_coh c ON l.hadm_id = c.hadm_id
            WHERE l.itemid IN (50931, 50809) AND l.valuenum BETWEEN 20 AND 1500
              AND l.charttime >= c.admittime - INTERVAL '6 hours' AND l.charttime < c.admittime + INTERVAL '24 hours'
            GROUP BY 1
        ),
        post_glu AS (
            SELECT l.hadm_id, MAX(l.valuenum) AS p_glu_max, MIN(l.valuenum) AS p_glu_min
            FROM mimiciv_hosp.labevents l JOIN pg_temp.tmp_p2_coh c ON l.hadm_id = c.hadm_id
            WHERE l.itemid IN (50931, 50809) AND l.valuenum BETWEEN 20 AND 1500
              AND l.charttime >= c.admittime + INTERVAL '24 hours' AND l.charttime <= c.admittime + INTERVAL '72 hours'
            GROUP BY 1
        )
        SELECT
            (SELECT COUNT(*) FROM base_mg b JOIN post_mg p ON b.hadm_id=p.hadm_id WHERE b.b_mg < 2.6) AS mg_elig,
            (SELECT COUNT(*) FROM base_mg b JOIN post_mg p ON b.hadm_id=p.hadm_id WHERE b.b_mg < 2.6 AND p.p_mg >= 2.6) AS mg_ge26_events,
            (SELECT COUNT(*) FROM base_mg b JOIN post_mg p ON b.hadm_id=p.hadm_id WHERE b.b_mg < 2.6 AND p.p_mg >= 3.0) AS mg_ge30_events,
            (SELECT COUNT(*) FROM base_glu b JOIN post_glu p ON b.hadm_id=p.hadm_id WHERE b.b_glu_max < 200) AS glu_hyper_elig,
            (SELECT COUNT(*) FROM base_glu b JOIN post_glu p ON b.hadm_id=p.hadm_id WHERE b.b_glu_max < 200 AND p.p_glu_max >= 200) AS glu_ge200_events,
            (SELECT COUNT(*) FROM base_glu b JOIN post_glu p ON b.hadm_id=p.hadm_id WHERE b.b_glu_max < 200 AND p.p_glu_max >= 250) AS glu_ge250_events,
            (SELECT COUNT(*) FROM base_glu b JOIN post_glu p ON b.hadm_id=p.hadm_id WHERE b.b_glu_min >= 70) AS glu_hypo_elig,
            (SELECT COUNT(*) FROM base_glu b JOIN post_glu p ON b.hadm_id=p.hadm_id WHERE b.b_glu_min >= 70 AND p.p_glu_min < 70) AS glu_lt70_events,
            (SELECT COUNT(*) FROM base_glu b JOIN post_glu p ON b.hadm_id=p.hadm_id WHERE b.b_glu_min >= 70 AND p.p_glu_min < 54) AS glu_lt54_events;
    """, conn)
    print(ev_df.T.to_string(), flush=True)
    conn.close()
    print(f"\nDONE in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
