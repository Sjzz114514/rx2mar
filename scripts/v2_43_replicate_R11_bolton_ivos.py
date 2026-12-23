"""
Pillar 5 — Pre-v2.4 Adapted, Architecture-Faithful Reanalysis of R11 (`PMC10787786`, Bolton et al.,
Nature Communications 2024; `WilliamBolton/iv_to_oral`, frozen commit
`a0b2522a0eaaf309f5c451a30194f55780c832a3`; Imperial College London).
Title: "Personalising intravenous to oral antibiotic switch decision making through fair interpretable machine learning"

Why rescued in v2.4:
  Prior v1.2 exclusion inaccurately described this repository as starting from pre-extracted CSVs and as a
  same-group predecessor to R2 (PMC13635169, UCL, 2026). Independent forensic audit (independent-audit) verified
  zero overlapping authors between Bolton 2024 (6 Imperial authors) and Ross 2026 (7 UCL authors), and
  confirmed end-to-end MIMIC-IV cohort/label construction starting directly from `mimiciv_derived.antibiotic`
  (backed by `hosp.prescriptions`) plus ICU vital signs and `Model_simplex` (`nn_model_simplex.py`).

Epistemic Classification — ADAPTED, ARCHITECTURE-FAITHFUL REANALYSIS:
  This script does NOT claim verbatim reproduction of Bolton et al.'s end-to-end notebooks; it reproduces
  the `1.1`/`1.5` cohort-and-label logic and `Model_simplex` architecture (`512->128->64->8->1`, including
  the consecutive ReLU layers, dropout=0.3, BatchNorm1d) alongside a LightGBM comparator, with seven explicit
  adaptations relative to the author repository (`1.3`, `1.5`, `1.6`):
    1. Vital extraction: official `mimiciv_derived.vitalsign` (13.5M rows) + `mimiciv_derived.gcs` (2.2M rows)
       identically across all arms (instead of scanning 313M unindexed `icu.chartevents` rows; omits rare
       non-core temperature/manual-cuff itemids).
    2. Cumulative mean/SD: true cumulative-to-date mean/SD across observed hours (instead of `1.3`'s `new_df2`
       expression when cumulative series exceed two observations).
    3. Preprocessing order: drop leading prior-PO days (`drop_prior_po_fun`) prior to within-fold scaling
       (instead of global preprocessing before dropping prior PO).
    4. Training population: full v2.0-approx cohort in Stage 1 (instead of Bolton's 50% preprocessing subset).
    5. Validation split: shared 5-fold `subject_id`-grouped CV (60/20/20 train/val/test per fold, invariant
       across all arms) preventing same-patient multi-stay leakage (instead of 70/15/15 stay-level split).
    6. Training budget & checkpoint selection: primary 15 epochs selecting minimum validation BCE loss for
       calibrated probabilities (instead of 50 epochs selecting maximum validation rounded-0.5 AUROC). To
       isolate this checkpoint-selection effect, Stage 1 ALSO runs a 50-epoch max-val-rounded-AUROC diagnostic
       row (`Model_simplex_960_50ep_maxValRoundAUROC`). Note: in author notebook `1.6` cell 7, min val BCE
       occurred at epoch 6 (0.3009, rounded val AUROC 0.6002), while max rounded val AUROC occurred at epoch 20
       (val BCE 0.7421, rounded val AUROC 0.8091; saved test loss 0.9327, test rounded AUROC 0.7582185025).
    7. Retrospective daily window: inheriting Bolton `1.3`, same-day `catch22` features aggregate the full
       calendar day (potentially including observations after an intra-day switch); therefore all results
       represent retrospective daily classification rather than strictly prospective intra-day prediction.

  Trained-checkpoint availability: notebook `1.6` actively calls `torch.save(..., 'switch_model_all.pt')` and
  notebook `1.10` comments out the short-model save while actively saving the long model; however, neither the
  GitHub repository (`a0b2522a`) nor Zenodo `10.5281/zenodo.10251521` (31 vs 29 files, verified 0 `.pt` files)
  includes exported `.pt` checkpoint weights.

  Metric parity: `functions_folder/nn_evaluate.py:81` and `nn_train.py:89` call
  `roc_auc_score(final_labels, final_predictions.round())` (NumPy round-to-even at 0.5), and `short.py:350-353`
  binarizes predictions at `[0.5427614, 0.7364093]` before calling `roc_auc_score` — i.e., balanced accuracy
  `(TPR + TNR)/2`. We report standard continuous-probability AUROC, `np.round(p)` balanced accuracy (matching
  `.round()` at exact 0.5 ties), and training-side validation-frozen Youden and FPR=10% operating metrics.

  Leak-free cross-arm evaluation guarantees (Protocol v2.4):
    - Shared deterministic `subject_id` 5-fold assignment across the full population ICU stay pool (so
      adding or removing any sensitivity arm cannot perturb any arm's fold assignment); for outer test
      fold `fi`, inner validation fold is `(fi + 1) % 5` and training is the remaining 3 folds.
    - Youden and FPR=10% thresholds are selected strictly on each fold's inner validation split (`va`), then
      applied per-row to the held-out test fold (`te`); cross-arm contrasts (`A_on_C`, `A_on_B`) apply Arm A's
      exact per-row fold-frozen thresholds (never fitted on the pooled OOF outcomes being evaluated).
    - `AnalysisB_CommonABC_FullModelOOF` merges each arm's full-arm OOF predictions directly on `(stay_id, date)`
      without re-preprocessing or re-predicting on sliced matrices (preserving full-history within-stay ffill).
    - `AnalysisB_CommonABC_CommonTrained` fits IQR/MinMax strictly on `tr` common rows, while applying IQR clip
      and within-stay forward-fill across the complete contiguous ICU stay history (`feat_df`) before extracting
      common `(stay_id, date)` rows (preventing missing intermediate days from altering retained imputations).

Three-Arm Exposure Substitution (exact `mimiciv_derived.antibiotic` 181-term vocabulary, zero expansion):
  - Arm A': Author `mimiciv_derived.antibiotic` (`hosp.prescriptions`-backed, `starttime >= intime AND < outtime`).
            Paired with same-stage sensitivity `A'_outtime_cap` capping `stoptime` at ICU `outtime`.
  - Arm B : Independent clean `hosp.emar` ONLY using its own 10-action whitelist (`ARM_B_EMAR_GIVEN`) and its
            own separate SQL query without referencing the `rx2mar` ontology (note: this shared script imports
            `rx2mar` solely for Arm C). Uses `pharmacy.route` with `COALESCE(starttime, entertime) <= charttime`.
  - Arm C : `rx2mar v2.1.2`-informed reconciliation (`hosp.emar` via `ONT.mimic_given | ONT.mimic_infusion_cont`
            + `classify_clinical_role` Layer-1 guard; `pharmacy.route` with `COALESCE(starttime, entertime) <=
            charttime` — noting `starttime` can precede `entertime`, so pharmacy entry is not guaranteed to
            precede administration; diagnostic share saved — then backward `poe.ordertime <= charttime` route
            fallback, then curated heuristic single-route IV/PO regex fallback for remaining NULL routes,
            tested in sensitivity `C_no_single_route_fb`) UNION `icu.inputevents` (excl `Rewritten`, `amount > 0`,
            exact author-vocab IV antimicrobial itemids), capped at `exit_time` and ICU stay window.

Outputs (read-only against all certified v1.1-v2.3 files; writes ONLY `R11_PMC10787786_*`):
  - `R11_PMC10787786_bolton_baseline_gate.csv`
  - `R11_PMC10787786_bolton_reclassification.csv`
  - `R11_PMC10787786_bolton_results.csv`
  - `R11_PMC10787786_bolton_paired_bootstrap.csv`
"""
from __future__ import annotations
import os

import re as _re
import sys
import time
import random
import warnings
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
import psycopg2
import pycatch22
import torch
from torch import nn, optim
from torch.utils.data import TensorDataset, DataLoader
import lightgbm as lgb
from sklearn.metrics import (
    roc_auc_score, average_precision_score, brier_score_loss,
    cohen_kappa_score, roc_curve,
)

warnings.filterwarnings("ignore")

ROOT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "src"))
from rx2mar.ontology import DrugOntologyV2, classify_clinical_role  # Used solely by Arm C

OUT_DIR = ROOT / "outputs" / "replication_v2"
ONT = DrugOntologyV2.from_file(ROOT / "configs" / "drug_ontology_v2.json")

# Verified 181/181 match to `SELECT DISTINCT LOWER(TRIM(antibiotic)) FROM mimiciv_derived.antibiotic`
AUTHOR_ABX_REGEX = (
    "(adoxa|ala-tet|alodox|amikacin|amikin|amoxicill|amphotericin|anidulafungin|ancef|clavulanate|"
    "ampicillin|augmentin|avelox|avidoxy|azactam|azithromycin|aztreonam|axetil|bactocill|bactrim|"
    "bactroban|bethkis|biaxin|bicillin l-a|cayston|cefazolin|cedax|cefoxitin|ceftazidime|cefaclor|"
    "cefadroxil|cefdinir|cefditoren|cefepime|cefotan|cefotetan|cefotaxime|ceftaroline|cefpodoxime|"
    "cefpirome|cefprozil|ceftibuten|ceftin|ceftriaxone|cefuroxime|cephalexin|cephalothin|cephapririn|"
    "chloramphenicol|cipro|ciprofloxacin|claforan|clarithromycin|cleocin|clindamycin|cubicin|"
    "dicloxacillin|dirithromycin|doryx|doxycy|duricef|dynacin|ery-tab|eryped|eryc|erythrocin|"
    "erythromycin|factive|flagyl|fortaz|furadantin|garamycin|gentamicin|kanamycin|keflex|kefzol|"
    "ketek|levaquin|levofloxacin|lincocin|linezolid|macrobid|macrodantin|maxipime|mefoxin|"
    "metronidazole|meropenem|methicillin|minocin|minocycline|monodox|monurol|morgidox|moxatag|"
    "moxifloxacin|mupirocin|myrac|nafcillin|neomycin|nicazel doxy 30|nitrofurantoin|norfloxacin|"
    "noroxin|ocudox|ofloxacin|omnicef|oracea|oraxyl|oxacillin|pc pen vk|pce dispertab|panixine|"
    "pediazole|penicillin|periostat|pfizerpen|piperacillin|tazobactam|primsol|proquin|raniclor|"
    "rifadin|rifampin|rocephin|smz-tmp|septra|solodyn|spectracef|streptomycin|sulfadiazine|"
    "sulfamethoxazole|trimethoprim|sulfatrim|sulfisoxazole|suprax|synercid|tazicef|tetracycline|"
    "timentin|tobramycin|unasyn|vancocin|vancomycin|vantin|vibativ|vibra-tabs|vibramycin|zinacef|"
    "zithromax|zosyn|zyvox)"
)

# Curated heuristic single-route fallback regexes for remaining NULL-route eMAR rows (tested in C_no_single_route_fb)
IV_ONLY_ABX_RE = (
    "(cefepime|piperacillin|tazobactam|zosyn|ceftriaxone|rocephin|cefazolin|ancef|kefzol|"
    "meropenem|aztreonam|ceftazidime|fortaz|cefotaxime|cefoxitin|cefotetan|ceftaroline|"
    "cubicin|gentamicin|tobramycin|amikacin|nafcillin|oxacillin|unasyn|timentin|synercid|"
    "vibativ|amphotericin|anidulafungin|ciprofloxacin iv|pfizerpen|ampicillin-sulbactam)"
)

PO_ONLY_ABX_RE = (
    "(vancomycin oral|amoxicillin|augmentin|cephalexin|keflex|nitrofurantoin|macrobid|macrodantin|"
    "cefpodoxime|vantin|cefadroxil|cefdinir|omnicef|cefuroxime axetil|ceftin|dicloxacillin|"
    "pen vk|penicillin v|monurol|oral liquid|tablet|capsule|chewable|oral susp|suspension|"
    "ciprofloxacin hcl|sulfameth/trimethoprim [ds]s|"
    "bactrim [ds]s|clarithromycin|biaxin|cefaclor|cefprozil|ceftibuten|cefixime|suprax|"
    "tetracycline|norfloxacin|demeclocycline|erythromycin base|ery-tab|eryped)"
)

# Exact ICU inputevents IV antimicrobial itemids matching AUTHOR_ABX_REGEX (excl GU Irrigant 226403 & non-vocab agents)
ICU_IV_AUTHOR_ABX_ITEMIDS = [
    225798, 225840, 225842, 225843, 225845, 225847, 225850, 225851,
    225853, 225855, 225859, 225860, 225865, 225866, 225875, 225879,
    225881, 225883, 225884, 225886, 225888, 225889, 225890, 225892,
    225893, 225898, 225899, 225900, 225902, 229059, 229587,
]

# Arm B independent 10-action whitelist (does NOT consult ONT)
ARM_B_EMAR_GIVEN = [
    "Administered", "Started", "Restarted", "Applied",
    "Delayed Administered", "Delayed Started", "Partial Administered",
    "Administered in Other Location", "Started in Other Location",
    "Administered Bolus from IV Drip",
]
# Arm C rx2mar ontology action set
RX2MAR_EMAR_GIVEN = sorted(ONT.mimic_given | ONT.mimic_infusion_cont)

VITAL_NAMES = sorted([
    "temperature",
    "blood pressure systolic",
    "blood pressure diastolic",
    "blood pressure mean",
    "heart rate",
    "respiratory rate",
    "o2 saturation pulseoxymetry",
    "gcs - eye opening",
    "gcs - motor response",
    "gcs - verbal response",
])

C22_NAMES = pycatch22.catch22_all([0.0, 1.0, 0.0, 1.0], catch24=False)["names"]
STAT_NAMES = C22_NAMES + ["_mean", "_std"]


# Architecture-faithful `functions_folder/nn_model_simplex.py` Model_simplex (incl. consecutive ReLU layers)
class ModelSimplex(nn.Module):
    def __init__(self, input_dim: int, output_dim: int = 1,
                 hid_dim: int = 512, hid_dim2: int = 128, hid_dim3: int = 64,
                 hid_dim4: int = 8, dropout: float = 0.3):
        super().__init__()
        self.layers = nn.Sequential(
            nn.BatchNorm1d(input_dim),
            nn.Linear(input_dim, hid_dim), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(hid_dim, hid_dim), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(hid_dim, hid_dim2), nn.ReLU(), nn.ReLU(),
            nn.Linear(hid_dim2, hid_dim2), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(hid_dim2, hid_dim3), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(hid_dim3, hid_dim3), nn.ReLU(), nn.Dropout(dropout),
            nn.Linear(hid_dim3, hid_dim4), nn.ReLU(), nn.Dropout(dropout),
        )
        self.layers2 = nn.Sequential(nn.Linear(hid_dim4, output_dim))

    def forward(self, x):
        return self.layers2(self.layers(x))


def build_bolton_11_labels(df: pd.DataFrame, verbatim_route_filter: bool = True) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Vectorized reproduction of Bolton `1.1_mimic_stayids.ipynb` (cells 1-3).
    Input columns: stay_id, route (or route_cls in {'IV','PO'}), starttime, stoptime.
    Returns (stays_df [pre-1.5], dates_df [pre-1.5]).
    """
    d = df.copy()
    if verbatim_route_filter:
        route_list = ["IV", "PO/NG", "PO", "NU", "ORAL"]
        d = d[d["route"].astype(str).str.contains("|".join(route_list), na=False, case=False)].copy()
        d = d.groupby("route").filter(lambda x: len(x) > 100)
        d["route_cls"] = d["route"].replace({"PO/NG": "PO", "NU": "PO", "ORAL": "PO"})
        d = d[d["route_cls"].isin(["IV", "PO"])].copy()
    else:
        d = d[d["route_cls"].isin(["IV", "PO"])].copy()

    if len(d) == 0:
        return pd.DataFrame(columns=["stay_id"]), pd.DataFrame(columns=["stay_id", "date", "iv_flag", "first_po_flag"])

    d["starttime"] = pd.to_datetime(d["starttime"])
    d["stoptime"] = pd.to_datetime(d["stoptime"])
    g = d.groupby(["stay_id", "route_cls"], as_index=False).agg(
        starttime=("starttime", "min"),
        stoptime=("stoptime", "max"),
    )
    iv = g[g["route_cls"] == "IV"][["stay_id", "starttime", "stoptime"]].rename(columns={"starttime": "iv_s", "stoptime": "iv_e"})
    po = g[g["route_cls"] == "PO"][["stay_id", "starttime", "stoptime"]].rename(columns={"starttime": "po_s", "stoptime": "po_e"})
    m = iv.merge(po, on="stay_id", how="inner")
    for c in ["iv_s", "iv_e", "po_s", "po_e"]:
        m[c] = m[c].dt.normalize()
    m = m[m["iv_e"] <= m["po_e"]].copy()
    m["iv_dur"] = (m["iv_e"] - m["iv_s"]).dt.days
    m["po_dur"] = (m["po_e"] - m["po_s"]).dt.days
    m["gap"] = (m["po_s"] - m["iv_e"]).dt.days
    m = m[(m["iv_dur"] >= 0) & (m["po_dur"] >= 0) & (m["iv_dur"] <= 7)].copy()
    # Cap extreme PO tails to avoid memory blowup (inner-joined with ICU vital dates anyway)
    m["po_e_cap"] = np.minimum(m["po_e"], m["iv_e"] + pd.Timedelta(days=120))

    if len(m) == 0:
        return m, pd.DataFrame(columns=["stay_id", "date", "iv_flag", "first_po_flag"])

    iv_rows, po_rows = [], []
    for r in m.itertuples(index=False):
        n_iv = int((r.iv_e - r.iv_s).days) + 1
        for k in range(n_iv):
            iv_rows.append((r.stay_id, r.iv_s + pd.Timedelta(days=k), 1.0))
        n_po = int((r.po_e_cap - r.po_s).days) + 1
        for k in range(n_po):
            po_rows.append((r.stay_id, r.po_s + pd.Timedelta(days=k), 1.0))
    iv_df = pd.DataFrame(iv_rows, columns=["stay_id", "date", "iv_flag"])
    po_df = pd.DataFrame(po_rows, columns=["stay_id", "date", "first_po_flag"])
    dates = iv_df.merge(po_df, on=["stay_id", "date"], how="outer").sort_values(["stay_id", "date"]).reset_index(drop=True)
    return m, dates


def apply_bolton_15_labels(merged_dates: pd.DataFrame) -> pd.DataFrame:
    """Bolton `1.5 cell 3` (`po_label_fun`) + `1.5 cell 6` (`drop_prior_po_fun`)."""
    d = merged_dates.sort_values(["stay_id", "date"]).reset_index(drop=True)
    d["po_flag"] = np.where(d["iv_flag"].isna(), 1, 0).astype(np.int8)
    has_iv_yet = (d["po_flag"] == 0).groupby(d["stay_id"]).cumsum() > 0
    return d[has_iv_yet].reset_index(drop=True)


def compute_bolton_catch22_features(vitals_df: pd.DataFrame) -> pd.DataFrame:
    """
    Adapted Bolton `1.3` + `1.5` (diff_fun) 960 features across 10 vital signs:
      - hourly mean within (stay_id, date, hour) across the full calendar day
      - current-day catch22 (22, NaN if n<=2) + mean + std (24)
      - true cumulative-to-date catch22 (22, NaN if n<=2) + mean + std (24)
      - daily first difference (`_difference`) within stay_id -> 960 features total.
    """
    t0 = time.time()
    v = vitals_df.groupby(["stay_id", "date", "hour", "vital"], as_index=False, sort=False)["val"].mean()
    sd_df = v[["stay_id", "date"]].drop_duplicates().sort_values(["stay_id", "date"]).reset_index(drop=True)
    sd_df["row_idx"] = np.arange(len(sd_df), dtype=np.int32)
    n_rows = len(sd_df)
    print(f"  [catch22] Computing 960 features on {n_rows:,d} (stay_id, date) rows across 10 vitals...", flush=True)

    sd_map = dict(zip(zip(sd_df["stay_id"].values, sd_df["date"].values), sd_df["row_idx"].values))
    v = v.sort_values(["vital", "stay_id", "date", "hour"]).reset_index(drop=True)

    mat = np.full((n_rows, len(VITAL_NAMES) * 48), np.nan, dtype=np.float32)

    for vi, vname in enumerate(VITAL_NAMES):
        sub = v[v["vital"] == vname]
        if len(sub) == 0:
            continue
        col_base = vi * 48
        sids = sub["stay_id"].values
        dates = sub["date"].values
        vals = sub["val"].values.astype(np.float64)

        n = len(sids)
        i = 0
        while i < n:
            sid = sids[i]
            j = i + 1
            while j < n and sids[j] == sid:
                j += 1
            cum_vals = []
            k = i
            while k < j:
                dt = dates[k]
                m = k + 1
                while m < j and dates[m] == dt:
                    m += 1
                day_arr = vals[k:m]
                day_list = day_arr.tolist()
                cum_vals.extend(day_list)
                ridx = sd_map[(sid, dt)]

                mat[ridx, col_base + 22] = np.mean(day_arr)
                if len(day_arr) >= 2:
                    mat[ridx, col_base + 23] = np.std(day_arr, ddof=1)
                if len(day_arr) >= 3:
                    mat[ridx, col_base:col_base + 22] = pycatch22.catch22_all(day_list, catch24=False)["values"]

                cum_arr = np.asarray(cum_vals, dtype=np.float64)
                mat[ridx, col_base + 46] = np.mean(cum_arr)
                if len(cum_arr) >= 2:
                    mat[ridx, col_base + 47] = np.std(cum_arr, ddof=1)
                if len(cum_arr) >= 3:
                    mat[ridx, col_base + 24:col_base + 46] = pycatch22.catch22_all(cum_vals, catch24=False)["values"]

                k = m
            i = j
        print(f"    vital {vi+1:2d}/10 ({vname:28s}) done ({time.time()-t0:.1f}s)", flush=True)

    mat[~np.isfinite(mat)] = np.nan
    diff_mat = np.full_like(mat, np.nan)
    same_stay = sd_df["stay_id"].values[1:] == sd_df["stay_id"].values[:-1]
    diff_mat[1:][same_stay] = mat[1:][same_stay] - mat[:-1][same_stay]

    full_mat = np.concatenate([mat, diff_mat], axis=1)
    col_names = []
    for suffix_d in ["", "_difference"]:
        for vname in VITAL_NAMES:
            for suffix_c in ["", "_current_stay"]:
                for sn in STAT_NAMES:
                    col_names.append(f"{vname}{sn}{suffix_c}{suffix_d}")

    feat_df = pd.DataFrame(full_mat, columns=col_names)
    feat_df.insert(0, "stay_id", sd_df["stay_id"].values)
    feat_df.insert(1, "date", pd.to_datetime(sd_df["date"].values))
    print(f"  [catch22] Finished shape={feat_df.shape} in {time.time()-t0:.1f}s", flush=True)
    return feat_df


def make_shared_subject_folds(subject_ids, n_splits: int = 5, seed: int = 2024) -> dict[int, int]:
    """Deterministic, arm-invariant subject_id -> fold assignment across the union of all arms."""
    uniq = sorted({int(s) for s in subject_ids})
    rng = np.random.RandomState(seed)
    perm = rng.permutation(uniq)
    return {int(s): int(i % n_splits) for i, s in enumerate(perm)}


def _clip_and_ffill_within_stay(X_in: np.ndarray, stays: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """Clip outliers to NaN and forward-fill within contiguous stay_id blocks (rows MUST be sorted by stay_id, date)."""
    X = X_in.copy()
    X[(X < lo) | (X > hi)] = np.nan
    for r in range(1, len(X)):
        if stays[r] == stays[r - 1]:
            nans = np.isnan(X[r])
            if nans.any():
                X[r, nans] = X[r - 1, nans]
    return X


def select_val_thresholds(y_val: np.ndarray, p_val: np.ndarray) -> tuple[float, float]:
    """Select Youden and FPR<=0.10 thresholds strictly on the fold's inner validation split.
    If no finite threshold satisfies FPR<=0.10 (e.g., degenerate tied scores), returns +inf so FPR=0<=0.10.
    """
    fpr, tpr, thr = roc_curve(y_val, p_val)
    finite = np.isfinite(thr)
    j = tpr - fpr
    thr_y = float(thr[np.argmax(np.where(finite, j, -np.inf))])
    ok10 = np.where((fpr <= 0.10) & finite)[0]
    thr_10 = float(thr[ok10[-1]]) if len(ok10) > 0 else float("inf")
    return thr_y, thr_10


def run_5fold_oof_shared(
    df: pd.DataFrame,
    feat_cols: list[str],
    fold_map: dict[int, int],
    full_hist_df: pd.DataFrame | None = None,
    device: str = "cuda",
    seed: int = 0,
    mlp_epochs: int = 15,
    mlp_select: str = "val_bce",
    run_lgb: bool = True,
) -> dict[str, np.ndarray]:
    """
    Runs arm-invariant 5-fold subject_id-grouped CV (60/20/20 train/val/test):
      - For outer test fold `fi`, inner validation fold is `(fi + 1) % 5`, training is remaining 3 folds.
      - Fits IQR bounds strictly on training target rows, applies within-stay ffill (over `full_hist_df`
        if provided so omitted intermediate days never alter retained imputations, else over `df`), fits
        MinMax strictly on training target rows.
      - Selects Youden & FPR<=0.10 thresholds strictly on the inner validation split and stores per-row
        frozen thresholds for each held-out test row (zero pooling-on-evaluation-outcome contamination).
    """
    assert df.index.is_monotonic_increasing and len(df) > 0
    # Verify sorted by (stay_id, date)
    s_vals = df["stay_id"].values
    d_vals = df["date"].values
    assert np.all((s_vals[1:] > s_vals[:-1]) | ((s_vals[1:] == s_vals[:-1]) & (d_vals[1:] >= d_vals[:-1]))), "df must be sorted by (stay_id, date)"

    X_all = df[feat_cols].values.astype(np.float32)
    y_all = df["po_flag"].values.astype(np.int32)
    stays_all = s_vals
    subjs_all = df["subject_id"].astype(int).values
    folds_all = np.asarray([fold_map[int(s)] for s in subjs_all], dtype=np.int32)

    hist_lookup = None
    X_hist_all = None
    stays_hist_all = None
    if full_hist_df is not None:
        h_s = full_hist_df["stay_id"].values
        h_d = full_hist_df["date"].values
        assert np.all((h_s[1:] > h_s[:-1]) | ((h_s[1:] == h_s[:-1]) & (h_d[1:] >= h_d[:-1]))), "full_hist_df must be sorted"
        X_hist_all = full_hist_df[feat_cols].values.astype(np.float32)
        stays_hist_all = h_s
        hist_key_to_pos = dict(zip(zip(h_s, h_d), np.arange(len(full_hist_df), dtype=np.int32)))
        df_to_hist_pos = np.asarray([hist_key_to_pos[(int(s), dt)] for s, dt in zip(s_vals, d_vals)], dtype=np.int32)
        hist_lookup = df_to_hist_pos

    n = len(df)
    oof_mlp = np.full(n, np.nan, dtype=np.float64)
    thr_y_mlp = np.full(n, np.nan, dtype=np.float64)
    thr_10_mlp = np.full(n, np.nan, dtype=np.float64)
    oof_lgb = np.full(n, np.nan, dtype=np.float64) if run_lgb else None
    thr_y_lgb = np.full(n, np.nan, dtype=np.float64) if run_lgb else None
    thr_10_lgb = np.full(n, np.nan, dtype=np.float64) if run_lgb else None

    def _transform_split(mask: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
        if hist_lookup is None:
            return _clip_and_ffill_within_stay(X_all[mask], stays_all[mask], lo, hi)
        target_stays = set(stays_all[mask].tolist())
        h_mask = np.isin(stays_hist_all, list(target_stays))
        h_filled = _clip_and_ffill_within_stay(X_hist_all[h_mask], stays_hist_all[h_mask], lo, hi)
        # Map original hist indices -> compact index inside h_filled
        h_orig_idx = np.flatnonzero(h_mask)
        pos_map = np.full(len(stays_hist_all), -1, dtype=np.int32)
        pos_map[h_orig_idx] = np.arange(len(h_orig_idx), dtype=np.int32)
        sel = pos_map[hist_lookup[mask]]
        assert np.all(sel >= 0), "Missing key in full_hist_df!"
        return h_filled[sel]

    for fi in range(5):
        va_fold = (fi + 1) % 5
        te_mask = (folds_all == fi)
        va_mask = (folds_all == va_fold)
        tr_mask = (~te_mask) & (~va_mask)

        # Strict zero-overlap subject_id assertion
        s_tr, s_va, s_te = set(subjs_all[tr_mask]), set(subjs_all[va_mask]), set(subjs_all[te_mask])
        assert s_tr.isdisjoint(s_va) and s_tr.isdisjoint(s_te) and s_va.isdisjoint(s_te)

        # Fit IQR strictly on training rows
        X_tr_raw = X_all[tr_mask]
        q1 = np.nanpercentile(X_tr_raw, 25, axis=0)
        q3 = np.nanpercentile(X_tr_raw, 75, axis=0)
        iqr = q3 - q1
        lo = q1 - 2.0 * iqr
        hi = q3 + 2.0 * iqr

        Xtr_f = _transform_split(tr_mask, lo, hi)
        Xva_f = _transform_split(va_mask, lo, hi)
        Xte_f = _transform_split(te_mask, lo, hi)

        mn = np.nanmin(Xtr_f, axis=0)
        mx = np.nanmax(Xtr_f, axis=0)
        rng_s = mx - mn
        rng_s[~np.isfinite(rng_s) | (rng_s == 0)] = 1.0
        mn[~np.isfinite(mn)] = 0.0

        Xtr_p = np.where(np.isfinite((Xtr_f - mn) / rng_s), np.clip((Xtr_f - mn) / rng_s, 0.0, 1.0), -1.0).astype(np.float32)
        Xva_p = np.where(np.isfinite((Xva_f - mn) / rng_s), np.clip((Xva_f - mn) / rng_s, -0.5, 1.5), -1.0).astype(np.float32)
        Xte_p = np.where(np.isfinite((Xte_f - mn) / rng_s), np.clip((Xte_f - mn) / rng_s, -0.5, 1.5), -1.0).astype(np.float32)

        y_tr, y_va = y_all[tr_mask], y_all[va_mask]

        # Train Model_simplex
        random.seed(seed + fi)
        np.random.seed(seed + fi)
        torch.manual_seed(seed + fi)
        if device == "cuda":
            torch.cuda.manual_seed_all(seed + fi)
        model = ModelSimplex(Xtr_p.shape[1], 1, 512, 128, 64, 8, 0.3).to(device)
        for p in model.parameters():
            nn.init.uniform_(p.data, -0.08, 0.08)
        ds = TensorDataset(torch.from_numpy(Xtr_p), torch.from_numpy(y_tr.astype(np.float32)))
        dl = DataLoader(ds, batch_size=256, shuffle=True, drop_last=(len(ds) % 256 == 1))
        opt = optim.Adam(model.parameters(), lr=0.001)
        crit = nn.BCEWithLogitsLoss()
        Xt_va = torch.from_numpy(Xva_p).to(device)
        yv_t = torch.from_numpy(y_va.astype(np.float32)).to(device)

        best_score = np.inf if mlp_select == "val_bce" else -np.inf
        best_st = None
        for _ in range(mlp_epochs):
            model.train()
            for bx, by in dl:
                bx, by = bx.to(device), by.to(device)
                opt.zero_grad()
                loss = crit(model(bx).squeeze(1), by)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                opt.step()
            model.eval()
            with torch.no_grad():
                logits_va = model(Xt_va).squeeze(1)
                if mlp_select == "val_bce":
                    sc = crit(logits_va, yv_t).item()
                    better = sc < best_score
                elif mlp_select == "val_round_auroc":
                    pv = torch.sigmoid(logits_va).cpu().numpy()
                    sc = float(roc_auc_score(y_va, np.round(pv))) if (y_va.sum() > 0 and (1 - y_va).sum() > 0) else 0.5
                    better = sc > best_score
                else:
                    raise ValueError(f"Unknown mlp_select={mlp_select}")
                if better:
                    best_score = sc
                    best_st = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        if best_st is not None:
            model.load_state_dict({k: v.to(device) for k, v in best_st.items()})
        model.eval()
        with torch.no_grad():
            va_p = torch.sigmoid(model(Xt_va).squeeze(1)).cpu().numpy()
            te_p = torch.sigmoid(model(torch.from_numpy(Xte_p).to(device)).squeeze(1)).cpu().numpy()
        ty, t10 = select_val_thresholds(y_va, va_p)
        oof_mlp[te_mask] = te_p
        thr_y_mlp[te_mask] = ty
        thr_10_mlp[te_mask] = t10

        if run_lgb:
            clf = lgb.LGBMClassifier(
                n_estimators=500, learning_rate=0.03, num_leaves=31,
                subsample=0.8, colsample_bytree=0.5, min_child_samples=30,
                random_state=seed + fi, n_jobs=-1, verbose=-1,
            )
            clf.fit(
                Xtr_p, y_tr,
                eval_set=[(Xva_p, y_va)],
                callbacks=[lgb.early_stopping(30, verbose=False)],
            )
            va_pl = clf.predict_proba(Xva_p)[:, 1]
            te_pl = clf.predict_proba(Xte_p)[:, 1]
            tyl, t10l = select_val_thresholds(y_va, va_pl)
            oof_lgb[te_mask] = te_pl
            thr_y_lgb[te_mask] = tyl
            thr_10_lgb[te_mask] = t10l

    assert np.all(np.isfinite(oof_mlp)) and np.all(np.isfinite(thr_y_mlp)) and np.all(~np.isnan(thr_10_mlp))
    out = {"mlp": oof_mlp, "thr_y_mlp": thr_y_mlp, "thr_10_mlp": thr_10_mlp}
    if run_lgb:
        assert np.all(np.isfinite(oof_lgb))
        out.update({"lgb": oof_lgb, "thr_y_lgb": thr_y_lgb, "thr_10_lgb": thr_10_lgb})
    return out


def metrics_dict(y_true: np.ndarray, y_prob: np.ndarray,
                 thr_youden: np.ndarray, thr_fpr10: np.ndarray) -> dict:
    """Evaluates continuous and fold-validation-frozen threshold metrics (NEVER fits thresholds on y_true)."""
    auc = float(roc_auc_score(y_true, y_prob))
    auprc = float(average_precision_score(y_true, y_prob))
    brier = float(brier_score_loss(y_true, y_prob))
    # NumPy np.round matches Bolton nn_evaluate.py:81 `final_predictions.round()` (round-to-even at 0.5)
    p_05 = (np.round(y_prob) == 1).astype(int)
    p_y = (y_prob >= thr_youden).astype(int)
    p_10 = (y_prob >= thr_fpr10).astype(int)
    pos = int((y_true == 1).sum())
    neg = int((y_true == 0).sum())
    tpr_05 = float(((p_05 == 1) & (y_true == 1)).sum() / pos) if pos > 0 else np.nan
    fpr_05 = float(((p_05 == 1) & (y_true == 0)).sum() / neg) if neg > 0 else np.nan
    auroc_round05 = 0.5 * (tpr_05 + (1.0 - fpr_05)) if (pos > 0 and neg > 0) else np.nan
    pred_pos_05_pct = float(p_05.mean() * 100.0)
    tpr_y = float(((p_y == 1) & (y_true == 1)).sum() / pos) if pos > 0 else np.nan
    fpr_y = float(((p_y == 1) & (y_true == 0)).sum() / neg) if neg > 0 else np.nan
    bal_acc_y = 0.5 * (tpr_y + (1.0 - fpr_y)) if (pos > 0 and neg > 0) else np.nan
    ppv_y = float(((p_y == 1) & (y_true == 1)).sum() / p_y.sum()) if p_y.sum() > 0 else np.nan
    fpr_10 = float(((p_10 == 1) & (y_true == 0)).sum() / neg) if neg > 0 else np.nan
    tpr_10 = float(((p_10 == 1) & (y_true == 1)).sum() / pos) if pos > 0 else np.nan
    bal_acc_10 = 0.5 * (tpr_10 + (1.0 - fpr_10)) if (pos > 0 and neg > 0) else np.nan
    return dict(
        auroc=auc, auroc_round05=auroc_round05, pred_pos_05_pct=pred_pos_05_pct,
        auprc=auprc, brier=brier, thr_source="fold_val_frozen",
        thr_youden=float(np.mean(thr_youden)), thr_youden_min=float(np.min(thr_youden)), thr_youden_max=float(np.max(thr_youden)),
        tpr_y=tpr_y, fpr_y=fpr_y, bal_acc_y=bal_acc_y, ppv_y=ppv_y,
        thr_fpr10=float(np.mean(thr_fpr10)), thr_fpr10_min=float(np.min(thr_fpr10)), thr_fpr10_max=float(np.max(thr_fpr10)),
        tpr_10=tpr_10, fpr_10=fpr_10, bal_acc_10=bal_acc_10,
    )


def paired_cluster_bootstrap_3arm(
    subjs, yA, yB, yC, pA, pB, pC, thr_yA, thr_10A, B=1000, seed=42
):
    """Fixed-prediction, fold-frozen-threshold subject_id-cluster bootstrap on strict common stay-days (B=1,000)."""
    uniq = np.unique(subjs)
    idx_by_s = defaultdict(list)
    for i, s in enumerate(subjs):
        idx_by_s[s].append(i)
    arrs = [np.asarray(idx_by_s[s], dtype=np.int32) for s in uniq]
    n_s = len(uniq)
    rng = np.random.RandomState(seed)

    def _calc(idx):
        ya, yb, yc = yA[idx], yB[idx], yC[idx]
        pa, pb, pc = pA[idx], pB[idx], pC[idx]
        ty, t10 = thr_yA[idx], thr_10A[idx]
        if ya.sum() == 0 or (1 - ya).sum() == 0 or yc.sum() == 0 or (1 - yc).sum() == 0 or yb.sum() == 0 or (1 - yb).sum() == 0:
            return None
        auc_AA = roc_auc_score(ya, pa)
        auc_AB = roc_auc_score(yb, pa)
        auc_AC = roc_auc_score(yc, pa)
        auc_BB = roc_auc_score(yb, pb)
        auc_CC = roc_auc_score(yc, pc)
        pr_AA = average_precision_score(ya, pa)
        pr_AC = average_precision_score(yc, pa)
        pr_CC = average_precision_score(yc, pc)
        br_AA = brier_score_loss(ya, pa)
        br_AB = brier_score_loss(yb, pa)
        br_AC = brier_score_loss(yc, pa)
        br_CC = brier_score_loss(yc, pc)
        py = (pa >= ty)
        p10 = (pa >= t10)
        p05 = (np.round(pa) == 1)
        tpr_05A = (p05 & (ya == 1)).sum() / (ya == 1).sum()
        fpr_05A = (p05 & (ya == 0)).sum() / (ya == 0).sum()
        tpr_05C = (p05 & (yc == 1)).sum() / (yc == 1).sum()
        fpr_05C = (p05 & (yc == 0)).sum() / (yc == 0).sum()
        tpr_yA = (py & (ya == 1)).sum() / (ya == 1).sum()
        tpr_yC = (py & (yc == 1)).sum() / (yc == 1).sum()
        fpr_yA = (py & (ya == 0)).sum() / (ya == 0).sum()
        fpr_yC = (py & (yc == 0)).sum() / (yc == 0).sum()
        ppv_yA = (py & (ya == 1)).sum() / py.sum() if py.sum() > 0 else np.nan
        ppv_yC = (py & (yc == 1)).sum() / py.sum() if py.sum() > 0 else np.nan
        fpr_10A = (p10 & (ya == 0)).sum() / (ya == 0).sum()
        fpr_10C = (p10 & (yc == 0)).sum() / (yc == 0).sum()
        tpr_10A = (p10 & (ya == 1)).sum() / (ya == 1).sum()
        tpr_10B = (p10 & (yb == 1)).sum() / (yb == 1).sum()
        tpr_10C = (p10 & (yc == 1)).sum() / (yc == 1).sum()
        return {
            "dAUROC_AonC_minus_AonA": auc_AC - auc_AA,
            "dAUROC_AonC_minus_AonB": auc_AC - auc_AB,
            "dAUROC_ConC_minus_AonC": auc_CC - auc_AC,
            "dAUROC_ConC_minus_AonA": auc_CC - auc_AA,
            "dAUROC_ConC_minus_BonB": auc_CC - auc_BB,
            "dAUROC_AonB_minus_AonA": auc_AB - auc_AA,
            "dBalAcc_Youden_AonC_minus_AonA": 0.5 * (tpr_yC + 1.0 - fpr_yC) - 0.5 * (tpr_yA + 1.0 - fpr_yA),
            "dBalAcc_FPR10_AonC_minus_AonA": 0.5 * (tpr_10C + 1.0 - fpr_10C) - 0.5 * (tpr_10A + 1.0 - fpr_10A),
            "dBalAcc_Round05_AonC_minus_AonA": 0.5 * (tpr_05C + 1.0 - fpr_05C) - 0.5 * (tpr_05A + 1.0 - fpr_05A),
            "dAUPRC_AonC_minus_AonA": pr_AC - pr_AA,
            "dAUPRC_ConC_minus_AonA": pr_CC - pr_AA,
            "dBrier_AonC_minus_AonA": br_AC - br_AA,
            "dBrier_AonC_minus_AonB": br_AC - br_AB,
            "dBrier_ConC_minus_AonA": br_CC - br_AA,
            "dFPR_Youden_pp_AonC_minus_AonA": (fpr_yC - fpr_yA) * 100.0,
            "dPPV_Youden_pp_AonC_minus_AonA": (ppv_yC - ppv_yA) * 100.0,
            "dFPR_10_pp_AonC_minus_AonA": (fpr_10C - fpr_10A) * 100.0,
            "dTPR_10_pp_AonC_minus_AonA": (tpr_10C - tpr_10A) * 100.0,
            "dTPR_10_pp_AonC_minus_AonB": (tpr_10C - tpr_10B) * 100.0,
        }

    pt = _calc(np.arange(len(subjs)))
    recs = defaultdict(list)
    for _ in range(B):
        draw = rng.randint(0, n_s, size=n_s)
        idx = np.concatenate([arrs[d] for d in draw])
        r = _calc(idx)
        if r is not None:
            for k, v in r.items():
                if np.isfinite(v):
                    recs[k].append(v)
    return [
        {
            "contrast": k,
            "est": float(est),
            "ci_lo": float(np.percentile(recs[k], 2.5)) if recs[k] else np.nan,
            "ci_hi": float(np.percentile(recs[k], 97.5)) if recs[k] else np.nan,
            "n_boot_valid": int(len(recs[k])),
            "n_boot_req": B,
        }
        for k, est in pt.items()
    ]


def paired_cluster_bootstrap_2arm(subjs, y0, y1, p0, p1, thr_y0, thr_100, lbl0, lbl1, B=1000, seed=42):
    """Fixed-prediction, fold-frozen-threshold 2-arm paired subject-cluster bootstrap for sensitivities."""
    uniq = np.unique(subjs)
    idx_by_s = defaultdict(list)
    for i, s in enumerate(subjs):
        idx_by_s[s].append(i)
    arrs = [np.asarray(idx_by_s[s], dtype=np.int32) for s in uniq]
    n_s = len(uniq)
    rng = np.random.RandomState(seed)

    def _calc(idx):
        a, b = y0[idx], y1[idx]
        pa, pb = p0[idx], p1[idx]
        ty, t10 = thr_y0[idx], thr_100[idx]
        if a.sum() == 0 or (1 - a).sum() == 0 or b.sum() == 0 or (1 - b).sum() == 0:
            return None
        auc_00 = roc_auc_score(a, pa)
        auc_01 = roc_auc_score(b, pa)
        auc_11 = roc_auc_score(b, pb)
        br_00 = brier_score_loss(a, pa)
        br_01 = brier_score_loss(b, pa)
        p10 = (pa >= t10)
        tpr_10_0 = (p10 & (a == 1)).sum() / (a == 1).sum()
        tpr_10_1 = (p10 & (b == 1)).sum() / (b == 1).sum()
        py = (pa >= ty)
        tpr_y_0 = (py & (a == 1)).sum() / (a == 1).sum()
        fpr_y_0 = (py & (a == 0)).sum() / (a == 0).sum()
        tpr_y_1 = (py & (b == 1)).sum() / (b == 1).sum()
        fpr_y_1 = (py & (b == 0)).sum() / (b == 0).sum()
        return {
            f"dAUROC_{lbl0}on{lbl1}_minus_{lbl0}on{lbl0}": auc_01 - auc_00,
            f"dAUROC_{lbl1}on{lbl1}_minus_{lbl0}on{lbl0}": auc_11 - auc_00,
            f"dBrier_{lbl0}on{lbl1}_minus_{lbl0}on{lbl0}": br_01 - br_00,
            f"dTPR_10_pp_{lbl0}on{lbl1}_minus_{lbl0}on{lbl0}": (tpr_10_1 - tpr_10_0) * 100.0,
            f"dBalAcc_Youden_{lbl0}on{lbl1}_minus_{lbl0}on{lbl0}": 0.5 * (tpr_y_1 + 1.0 - fpr_y_1) - 0.5 * (tpr_y_0 + 1.0 - fpr_y_0),
        }

    pt = _calc(np.arange(len(subjs)))
    recs = defaultdict(list)
    for _ in range(B):
        draw = rng.randint(0, n_s, size=n_s)
        idx = np.concatenate([arrs[d] for d in draw])
        r = _calc(idx)
        if r is not None:
            for k, v in r.items():
                if np.isfinite(v):
                    recs[k].append(v)
    return [
        {
            "contrast": k,
            "est": float(est),
            "ci_lo": float(np.percentile(recs[k], 2.5)) if recs[k] else np.nan,
            "ci_hi": float(np.percentile(recs[k], 97.5)) if recs[k] else np.nan,
            "n_boot_valid": int(len(recs[k])),
            "n_boot_req": B,
        }
        for k, est in pt.items()
    ]


def attach_oof(df: pd.DataFrame, oof: dict[str, np.ndarray], prefix: str) -> pd.DataFrame:
    out = df[["stay_id", "date", "subject_id", "po_flag"]].copy()
    out.rename(columns={"po_flag": f"y_{prefix}"}, inplace=True)
    out[f"mlp_{prefix}"] = oof["mlp"]
    out[f"ty_mlp_{prefix}"] = oof["thr_y_mlp"]
    out[f"t10_mlp_{prefix}"] = oof["thr_10_mlp"]
    out[f"lgb_{prefix}"] = oof["lgb"]
    out[f"ty_lgb_{prefix}"] = oof["thr_y_lgb"]
    out[f"t10_lgb_{prefix}"] = oof["thr_10_lgb"]
    return out


def pairwise_reclass_stats(pool: list[int], d0: pd.DataFrame, d1: pd.DataFrame) -> dict:
    e0, e1 = set(d0["stay_id"]), set(d1["stay_id"])
    y0_s = np.isin(pool, list(e0)).astype(int)
    y1_s = np.isin(pool, list(e1)).astype(int)
    sw0 = d0[d0["po_flag"] == 1].groupby("stay_id")["date"].min()
    sw1 = d1[d1["po_flag"] == 1].groupby("stay_id")["date"].min()
    csw = sw0.index.intersection(sw1.index)
    diff = (sw1.loc[csw] - sw0.loc[csw]).dt.days.values if len(csw) else np.array([])
    k0 = d0[["stay_id", "date", "po_flag"]].rename(columns={"po_flag": "y0"})
    k1 = d1[["stay_id", "date", "po_flag"]].rename(columns={"po_flag": "y1"})
    kk = k0.merge(k1, on=["stay_id", "date"])
    return {
        "n_stays_0": len(e0), "n_stays_1": len(e1),
        "stays_0_only": len(e0 - e1), "stays_1_only": len(e1 - e0),
        "stays_common": len(e0 & e1),
        "stays_kappa": float(cohen_kappa_score(y0_s, y1_s)),
        "n_sw_common": len(csw),
        "sw_mean_d": float(np.mean(diff)) if len(diff) else np.nan,
        "sw_pct_nonzero": float((diff != 0).mean() * 100.0) if len(diff) else np.nan,
        "sw_pct_earlier": float((diff < 0).mean() * 100.0) if len(diff) else np.nan,
        "sw_pct_later": float((diff > 0).mean() * 100.0) if len(diff) else np.nan,
        "n_sw_earlier": int((diff < 0).sum()) if len(diff) else 0,
        "n_sw_later": int((diff > 0).sum()) if len(diff) else 0,
        "common_days": len(kk),
        "day_0_to_1": int(((kk.y0 == 0) & (kk.y1 == 1)).sum()),
        "day_1_to_0": int(((kk.y0 == 1) & (kk.y1 == 0)).sum()),
        "day_kappa": float(cohen_kappa_score(kk.y0, kk.y1)) if len(kk) else np.nan,
    }


def main():
    t_start = time.time()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"[R11 PMC10787786 Bolton 2024 — v2.4 leak-free] Starting on device={device}...", flush=True)

    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()
    cur.execute("SET work_mem = '512MB'; SET max_parallel_workers_per_gather = 8;")

    # 1. Load all ICU stays with conservative admission-level calendar bounds
    cur.execute("""
        SELECT
            ie.subject_id, ie.hadm_id, ie.stay_id, ie.intime, ie.outtime,
            LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time,
            p.anchor_year_group,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_lo,
            (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) AS adm_yr_hi
        FROM mimiciv_icu.icustays ie
        JOIN mimiciv_hosp.admissions a ON ie.hadm_id = a.hadm_id
        JOIN mimiciv_hosp.patients p ON ie.subject_id = p.subject_id
    """)
    icu_df = pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])
    print(f"  Total ICU stays in MIMIC-IV v3.1: {len(icu_df):,d}", flush=True)
    stay_to_subj = dict(zip(icu_df["stay_id"].values, icu_df["subject_id"].values))
    v20_stays = set(icu_df.loc[icu_df["anchor_year_group"] <= "2017 - 2019", "stay_id"])
    v20_hi_stays = set(icu_df.loc[icu_df["adm_yr_hi"] <= 2019, "stay_id"])
    hi_stays = set(icu_df.loc[icu_df["adm_yr_lo"] >= 2017, "stay_id"])
    cb_stays = set(icu_df.loc[(icu_df["adm_yr_lo"] < 2017) & (icu_df["adm_yr_hi"] >= 2017), "stay_id"])
    print(f"  v2.0-approx={len(v20_stays):,d} | adm_yr_hi<=2019={len(v20_hi_stays):,d} | High-eMAR={len(hi_stays):,d} | Cross-Bound={len(cb_stays):,d}", flush=True)

    # 2. Arm A' (mimiciv_derived.antibiotic)
    cur.execute("SELECT stay_id, antibiotic, route, starttime, stoptime FROM mimiciv_derived.antibiotic WHERE stay_id IS NOT NULL")
    ab_a_raw = pd.DataFrame(cur.fetchall(), columns=["stay_id", "antibiotic", "route", "starttime", "stoptime"])
    print(f"  Arm A' raw rows: {len(ab_a_raw):,d} ({ab_a_raw['stay_id'].nunique():,d} stays)", flush=True)

    # 3. Materialize adm_yr_hi >= 2017 ICU stays
    cur.execute("""
        CREATE TEMP TABLE tmp_r11_icu AS
        SELECT
            ie.subject_id, ie.hadm_id, ie.stay_id, ie.intime, ie.outtime,
            LEAST(a.dischtime, COALESCE(a.deathtime, a.dischtime)) AS exit_time
        FROM mimiciv_icu.icustays ie
        JOIN mimiciv_hosp.admissions a ON ie.hadm_id = a.hadm_id
        JOIN mimiciv_hosp.patients p ON ie.subject_id = p.subject_id
        WHERE (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 2) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) >= 2017;
        CREATE INDEX idx_tmp_r11_hadm ON tmp_r11_icu (hadm_id);
        CREATE UNIQUE INDEX idx_tmp_r11_stay ON tmp_r11_icu (stay_id);
        ANALYZE tmp_r11_icu;
    """)

    # Fast loose index scan on emar_idx04 for antibiotic medication strings
    cur.execute("""
        WITH RECURSIVE t AS (
            (SELECT medication FROM mimiciv_hosp.emar WHERE medication IS NOT NULL ORDER BY medication LIMIT 1)
            UNION ALL
            SELECT (SELECT medication FROM mimiciv_hosp.emar WHERE medication > t.medication ORDER BY medication LIMIT 1)
            FROM t WHERE t.medication IS NOT NULL
        )
        SELECT medication FROM t WHERE medication IS NOT NULL;
    """)
    all_emar_meds = [r[0] for r in cur.fetchall()]
    pat_abx = _re.compile(AUTHOR_ABX_REGEX, _re.I)
    pat_b_excl = _re.compile(r"(cream|desensitization|ophth oint|gel)", _re.I)
    pat_c_excl = _re.compile(r"(cream|desensitization|ophth oint|gel|ophth|otic|topical|neb|inhal|lock|irrig|eye|ear)", _re.I)
    b_med_list = sorted([m for m in all_emar_meds if pat_abx.search(m) and not pat_b_excl.search(m)])
    c_med_list = sorted([m for m in all_emar_meds if pat_abx.search(m) and not pat_c_excl.search(m)])
    print(f"  eMAR matched med strings: B={len(b_med_list)}, C={len(c_med_list)}", flush=True)

    # Separate SQL query for Arm B (strictly uses ARM_B_EMAR_GIVEN, never touches RX2MAR_EMAR_GIVEN!)
    t_em = time.time()
    cur.execute("""
        CREATE TEMP TABLE tmp_r11_emar_b AS
        SELECT ie.stay_id, e.medication, e.event_txt, e.pharmacy_id, e.charttime
        FROM mimiciv_hosp.emar e
        JOIN tmp_r11_icu ie ON e.hadm_id = ie.hadm_id
          AND e.charttime >= ie.intime AND e.charttime < ie.outtime
        WHERE e.medication = ANY(%s)
          AND e.event_txt = ANY(%s);
        ANALYZE tmp_r11_emar_b;
    """, (b_med_list, ARM_B_EMAR_GIVEN))

    # Separate SQL query for Arm C (uses RX2MAR_EMAR_GIVEN and exit_time cap)
    cur.execute("""
        CREATE TEMP TABLE tmp_r11_emar_c AS
        SELECT ie.stay_id, e.medication, e.event_txt, e.pharmacy_id, e.poe_id, e.charttime
        FROM mimiciv_hosp.emar e
        JOIN tmp_r11_icu ie ON e.hadm_id = ie.hadm_id
          AND e.charttime >= ie.intime AND e.charttime < ie.outtime
          AND e.charttime <= ie.exit_time
        WHERE e.medication = ANY(%s)
          AND e.event_txt = ANY(%s);
        ANALYZE tmp_r11_emar_c;
    """, (c_med_list, RX2MAR_EMAR_GIVEN))
    print(f"  Separate Arm B & Arm C eMAR scans finished in {time.time()-t_em:.1f}s", flush=True)

    # Parallel hash join to pharmacy (capture both ph_time and raw starttime/entertime for causal diagnostic)
    cur.execute("""
        CREATE TEMP TABLE tmp_r11_pids AS
        SELECT DISTINCT pharmacy_id FROM (
            SELECT pharmacy_id FROM tmp_r11_emar_b WHERE pharmacy_id IS NOT NULL
            UNION
            SELECT pharmacy_id FROM tmp_r11_emar_c WHERE pharmacy_id IS NOT NULL
        ) u;
        CREATE UNIQUE INDEX idx_tmp_r11_pids ON tmp_r11_pids (pharmacy_id);
        ANALYZE tmp_r11_pids;
    """)
    cur.execute("SET enable_nestloop = off;")
    cur.execute("""
        CREATE TEMP TABLE tmp_r11_ph AS
        SELECT DISTINCT ON (ph.pharmacy_id)
               ph.pharmacy_id,
               UPPER(TRIM(COALESCE(ph.route, ''))) AS ph_route,
               COALESCE(ph.starttime, ph.entertime) AS ph_time,
               ph.starttime AS ph_starttime,
               ph.entertime AS ph_entertime
        FROM mimiciv_hosp.pharmacy ph
        JOIN tmp_r11_pids p ON ph.pharmacy_id = p.pharmacy_id
        ORDER BY ph.pharmacy_id, COALESCE(ph.starttime, ph.entertime) ASC NULLS LAST,
                 COALESCE(ph.stoptime, ph.starttime) ASC NULLS LAST;
        CREATE UNIQUE INDEX idx_tmp_r11_ph ON tmp_r11_ph (pharmacy_id);
        ANALYZE tmp_r11_ph;
    """)

    # Arm B joined rows
    cur.execute("""
        SELECT e.stay_id, ph.ph_route, e.charttime
        FROM tmp_r11_emar_b e
        JOIN tmp_r11_ph ph
          ON e.pharmacy_id = ph.pharmacy_id
         AND ph.ph_time <= e.charttime
        WHERE ph.ph_route <> ''
    """)
    ab_b_raw = pd.DataFrame(cur.fetchall(), columns=["stay_id", "route", "starttime"])
    ab_b_raw["stoptime"] = ab_b_raw["starttime"]
    ab_b_raw["route_cls"] = np.where(ab_b_raw["route"].isin({"IV", "IV DRIP", "IV BOLUS"}), "IV",
                            np.where(ab_b_raw["route"].isin({"PO", "PO/NG", "NU", "ORAL"}), "PO", ""))
    print(f"  Arm B raw eMAR rows (independent query): {len(ab_b_raw):,d} ({ab_b_raw['stay_id'].nunique():,d} stays)", flush=True)

    # Arm C joined rows (with entertime diagnostic)
    cur.execute("""
        SELECT e.stay_id, e.medication, e.poe_id, e.charttime,
               COALESCE(ph.ph_route, '') AS ph_route,
               ph.ph_starttime, ph.ph_entertime
        FROM tmp_r11_emar_c e
        LEFT JOIN tmp_r11_ph ph
          ON e.pharmacy_id = ph.pharmacy_id
         AND ph.ph_time <= e.charttime
    """)
    c_em = pd.DataFrame(cur.fetchall(), columns=["stay_id", "medication", "poe_id", "charttime", "ph_route", "ph_starttime", "ph_entertime"])
    c_em["medication"] = c_em["medication"].fillna("")
    ph_matched = c_em["ph_route"] != ""
    n_ph_matched = int(ph_matched.sum())
    n_ph_ent_gt_ct = int((ph_matched & c_em["ph_entertime"].notna() & (pd.to_datetime(c_em["ph_entertime"]) > pd.to_datetime(c_em["charttime"]))).sum())
    n_ph_ent_null = int((ph_matched & c_em["ph_entertime"].isna()).sum())
    pct_ph_ent_gt_ct = (n_ph_ent_gt_ct / n_ph_matched * 100.0) if n_ph_matched > 0 else 0.0
    print(f"  Arm C pharmacy causal check: matched={n_ph_matched:,d}, entertime>charttime={n_ph_ent_gt_ct:,d} ({pct_ph_ent_gt_ct:.2f}%), entertime_null={n_ph_ent_null:,d}", flush=True)

    # Backward POE fallback for Arm C
    null_poe_ids = sorted(c_em.loc[(c_em["ph_route"] == "") & (c_em["poe_id"].notna()), "poe_id"].unique().tolist())
    c_em["poe_route"] = ""
    if null_poe_ids:
        cur.execute("CREATE TEMP TABLE tmp_r11_npoe (poe_id TEXT PRIMARY KEY);")
        cur.executemany("INSERT INTO tmp_r11_npoe VALUES (%s)", [(p,) for p in null_poe_ids])
        cur.execute("ANALYZE tmp_r11_npoe;")
        cur.execute("""
            SELECT pd.poe_id, pd.poe_seq, p.ordertime, UPPER(TRIM(pd.field_value)) AS poe_route
            FROM mimiciv_hosp.poe_detail pd
            JOIN tmp_r11_npoe n ON pd.poe_id = n.poe_id
            JOIN mimiciv_hosp.poe p ON p.poe_id = pd.poe_id AND p.poe_seq = pd.poe_seq
            WHERE pd.field_name = 'Route'
        """)
        poe_route_df = pd.DataFrame(cur.fetchall(), columns=["poe_id", "poe_seq", "ordertime", "poe_route"])
        if len(poe_route_df) > 0:
            need = (c_em["ph_route"] == "") & c_em["poe_id"].notna() & c_em["charttime"].notna()
            sub_need = c_em.loc[need, ["poe_id", "charttime"]].reset_index()
            sub_need["poe_id"] = sub_need["poe_id"].astype(str)
            sub_need["charttime"] = pd.to_datetime(sub_need["charttime"]).astype("datetime64[ns]")
            pr = poe_route_df.loc[poe_route_df["poe_id"].notna() & poe_route_df["ordertime"].notna()].copy()
            pr["poe_id"] = pr["poe_id"].astype(str)
            pr["ordertime"] = pd.to_datetime(pr["ordertime"]).astype("datetime64[ns]")
            pr = pr.sort_values(["ordertime", "poe_seq"])
            if len(pr) > 0:
                m_poe = pd.merge_asof(
                    sub_need.sort_values("charttime"), pr,
                    left_on="charttime", right_on="ordertime",
                    by="poe_id", direction="backward", allow_exact_matches=True,
                ).set_index("index")
                c_em.loc[m_poe.index, "poe_route"] = m_poe["poe_route"].fillna("").values

    u_cm = c_em[["medication", "ph_route", "poe_route"]].drop_duplicates().copy()
    u_cm["eff_route"] = np.where(u_cm["ph_route"] != "", u_cm["ph_route"], u_cm["poe_route"])
    u_cm["rx2_role"] = [classify_clinical_role(r.medication, r.eff_route) for r in u_cm.itertuples()]
    u_cm["is_iv_only"] = u_cm["medication"].str.lower().str.contains(IV_ONLY_ABX_RE, regex=True)
    u_cm["is_po_only"] = u_cm["medication"].str.lower().str.contains(PO_ONLY_ABX_RE, regex=True)
    c_em = c_em.merge(u_cm, on=["medication", "ph_route", "poe_route"], how="left")
    n_l1_drop = int((c_em["rx2_role"] != "therapeutic").sum())
    c_em = c_em[c_em["rx2_role"] == "therapeutic"].copy()

    iv_routes = {"IV", "IV DRIP", "IV BOLUS", "IVPCA", "IVPB", "PB"}
    po_routes = {"PO", "PO/NG", "NU", "ORAL", "NG", "OG", "PO/OG", "PEG", "GT", "JT", "ENTERAL"}
    c_em["route_cls"] = np.where(c_em["eff_route"].isin(iv_routes), "IV",
                        np.where(c_em["eff_route"].isin(po_routes), "PO",
                        np.where((c_em["eff_route"] == "") & c_em["is_iv_only"] & (~c_em["is_po_only"]), "IV",
                        np.where((c_em["eff_route"] == "") & c_em["is_po_only"] & (~c_em["is_iv_only"]), "PO", ""))))
    n_fb = int(((c_em["eff_route"] == "") & c_em["route_cls"].isin(["IV", "PO"])).sum())
    print(f"  Arm C L1_drop={n_l1_drop:,d}, heuristic_fb={n_fb:,d}", flush=True)

    c_em_ok = c_em[c_em["route_cls"].isin(["IV", "PO"])][["stay_id", "route_cls", "charttime"]].copy()
    c_em_ok.columns = ["stay_id", "route_cls", "starttime"]
    c_em_ok["stoptime"] = c_em_ok["starttime"]

    c_em_nofb = c_em[(c_em["eff_route"] != "") & c_em["route_cls"].isin(["IV", "PO"])][["stay_id", "route_cls", "charttime"]].copy()
    c_em_nofb.columns = ["stay_id", "route_cls", "starttime"]
    c_em_nofb["stoptime"] = c_em_nofb["starttime"]

    # Arm C ICU inputevents IV antimicrobials
    cur.execute("""
        SELECT ie.stay_id, inp.starttime,
               LEAST(COALESCE(inp.endtime, inp.starttime), ie.outtime, ie.exit_time) AS stoptime
        FROM mimiciv_icu.inputevents inp
        JOIN tmp_r11_icu ie ON inp.hadm_id = ie.hadm_id
          AND inp.starttime >= ie.intime AND inp.starttime < ie.outtime
          AND inp.starttime <= ie.exit_time
        WHERE inp.itemid = ANY(%s)
          AND COALESCE(inp.statusdescription, '') <> 'Rewritten'
          AND COALESCE(inp.amount, 0) > 0
    """, (ICU_IV_AUTHOR_ABX_ITEMIDS,))
    c_icu = pd.DataFrame(cur.fetchall(), columns=["stay_id", "starttime", "stoptime"])
    c_icu["route_cls"] = "IV"
    c_icu["stoptime"] = np.maximum(pd.to_datetime(c_icu["stoptime"]), pd.to_datetime(c_icu["starttime"]))

    ab_c_raw = pd.concat([c_em_ok, c_icu[["stay_id", "route_cls", "starttime", "stoptime"]]], ignore_index=True)
    ab_c_nofb = pd.concat([c_em_nofb, c_icu[["stay_id", "route_cls", "starttime", "stoptime"]]], ignore_index=True)

    # 4. Build Bolton 1.1 (pre-1.5) labels for ALL arms & sensitivities
    st_A_v20, dt_A_v20 = build_bolton_11_labels(ab_a_raw[ab_a_raw["stay_id"].isin(v20_stays)], verbatim_route_filter=True)
    st_A_v20_hi, dt_A_v20_hi = build_bolton_11_labels(ab_a_raw[ab_a_raw["stay_id"].isin(v20_hi_stays)], verbatim_route_filter=True)
    st_A_hi, dt_A_hi = build_bolton_11_labels(ab_a_raw[ab_a_raw["stay_id"].isin(hi_stays)], verbatim_route_filter=True)
    st_B_hi, dt_B_hi = build_bolton_11_labels(ab_b_raw[ab_b_raw["stay_id"].isin(hi_stays)], verbatim_route_filter=False)
    st_B_hi_verb, _ = build_bolton_11_labels(ab_b_raw[ab_b_raw["stay_id"].isin(hi_stays)], verbatim_route_filter=True)
    st_C_hi, dt_C_hi = build_bolton_11_labels(ab_c_raw[ab_c_raw["stay_id"].isin(hi_stays)], verbatim_route_filter=False)
    st_C_hi_nofb, dt_C_hi_nofb = build_bolton_11_labels(ab_c_nofb[ab_c_nofb["stay_id"].isin(hi_stays)], verbatim_route_filter=False)

    # Pure isolated outtime cap (NO np.maximum(stoptime, starttime) floor, since primary A' does not floor inverted rows!)
    stay_out_map = dict(zip(icu_df["stay_id"].values, pd.to_datetime(icu_df["outtime"]).values))
    ab_a_cap = ab_a_raw[ab_a_raw["stay_id"].isin(hi_stays)].copy()
    _st_a = pd.to_datetime(ab_a_cap["starttime"])
    _en_a = pd.to_datetime(ab_a_cap["stoptime"])
    _out_a = ab_a_cap["stay_id"].map(stay_out_map)
    n_ab_raw_inverted = int((_en_a < _st_a).sum())
    n_ab_raw_out_lt_st = int((_out_a < _st_a).sum())
    n_ab_raw_en_gt_out = int((_en_a > _out_a).sum())
    ab_a_cap["stoptime"] = np.where(_en_a.notna() & _out_a.notna(), np.minimum(_en_a, _out_a), _en_a)
    st_A_hi_cap, dt_A_hi_cap = build_bolton_11_labels(ab_a_cap, verbatim_route_filter=True)
    # Also record the legacy cap+floor stay count (for exact quantification of the P0-02 discrepancy)
    ab_a_cap_floor = ab_a_cap.copy()
    ab_a_cap_floor["stoptime"] = np.maximum(pd.to_datetime(ab_a_cap_floor["stoptime"]), _st_a)
    st_A_hi_cap_floor, _ = build_bolton_11_labels(ab_a_cap_floor, verbatim_route_filter=True)
    print(f"  [Outtime-cap audit] raw_rows={len(ab_a_cap):,d}, en<st={n_ab_raw_inverted:,d}, out<st={n_ab_raw_out_lt_st:,d}, en>out={n_ab_raw_en_gt_out:,d}, pure_cap={len(st_A_hi_cap):,d}, cap_plus_floor={len(st_A_hi_cap_floor):,d}", flush=True)

    st_A_cb, dt_A_cb = build_bolton_11_labels(ab_a_raw[ab_a_raw["stay_id"].isin(cb_stays)], verbatim_route_filter=True)
    st_B_cb, dt_B_cb = build_bolton_11_labels(ab_b_raw[ab_b_raw["stay_id"].isin(cb_stays)], verbatim_route_filter=False)
    st_C_cb, dt_C_cb = build_bolton_11_labels(ab_c_raw[ab_c_raw["stay_id"].isin(cb_stays)], verbatim_route_filter=False)

    print(f"\n  [Pre-1.5 Stay Counts] v2.0 A'={len(st_A_v20):,d} (adm_yr_hi<=2019={len(st_A_v20_hi):,d}) | "
          f"High-eMAR A'={len(st_A_hi):,d}, A'_cap={len(st_A_hi_cap):,d}, B={len(st_B_hi):,d} (verb={len(st_B_hi_verb):,d}), "
          f"C={len(st_C_hi):,d}, C_nofb={len(st_C_hi_nofb):,d}", flush=True)

    # 5. Fetch 10 vital signs for union of ALL stays (incl. sensitivities!)
    union_stays = sorted(
        set(st_A_v20["stay_id"]) | set(st_A_v20_hi["stay_id"])
        | set(st_A_hi["stay_id"]) | set(st_A_hi_cap["stay_id"])
        | set(st_B_hi["stay_id"]) | set(st_C_hi["stay_id"]) | set(st_C_hi_nofb["stay_id"])
        | set(st_A_cb["stay_id"]) | set(st_B_cb["stay_id"]) | set(st_C_cb["stay_id"])
    )
    print(f"  Fetching mimiciv_derived.vitalsign + gcs for {len(union_stays):,d} union stays...", flush=True)
    cur.execute("CREATE TEMP TABLE tmp_r11_ustays (stay_id INT PRIMARY KEY);")
    cur.executemany("INSERT INTO tmp_r11_ustays VALUES (%s)", [(int(s),) for s in union_stays])
    cur.execute("ANALYZE tmp_r11_ustays;")
    t_ce = time.time()
    cur.execute("""
        SELECT vs.stay_id, vs.charttime, vs.heart_rate, vs.sbp, vs.sbp_ni, vs.dbp, vs.dbp_ni,
               vs.mbp, vs.mbp_ni, vs.resp_rate, vs.temperature, vs.spo2
        FROM mimiciv_derived.vitalsign vs
        JOIN tmp_r11_ustays u ON vs.stay_id = u.stay_id
    """)
    vs_df = pd.DataFrame(cur.fetchall(), columns=["stay_id", "charttime", "heart_rate", "sbp", "sbp_ni", "dbp", "dbp_ni", "mbp", "mbp_ni", "resp_rate", "temperature", "spo2"])
    cur.execute("""
        SELECT g.stay_id, g.charttime, g.gcs_eyes, g.gcs_motor, g.gcs_verbal
        FROM mimiciv_derived.gcs g
        JOIN tmp_r11_ustays u ON g.stay_id = u.stay_id
    """)
    gcs_df = pd.DataFrame(cur.fetchall(), columns=["stay_id", "charttime", "gcs_eyes", "gcs_motor", "gcs_verbal"])
    conn.close()
    print(f"  Fetched vitalsign={len(vs_df):,d}, gcs={len(gcs_df):,d} in {time.time()-t_ce:.1f}s", flush=True)

    parts = []
    vs_ct = pd.to_datetime(vs_df["charttime"])
    vs_df["date"] = vs_ct.dt.date
    vs_df["hour"] = vs_ct.dt.hour.astype(np.int8)
    for col, vlbl in [
        ("heart_rate", "heart rate"),
        ("sbp", "blood pressure systolic"), ("sbp_ni", "blood pressure systolic"),
        ("dbp", "blood pressure diastolic"), ("dbp_ni", "blood pressure diastolic"),
        ("mbp", "blood pressure mean"), ("mbp_ni", "blood pressure mean"),
        ("resp_rate", "respiratory rate"),
        ("temperature", "temperature"),
        ("spo2", "o2 saturation pulseoxymetry"),
    ]:
        s = vs_df[["stay_id", "date", "hour", col]].dropna(subset=[col]).copy()
        s.columns = ["stay_id", "date", "hour", "val"]
        s["val"] = s["val"].astype(np.float64)
        s["vital"] = vlbl
        parts.append(s)
    del vs_df
    g_ct = pd.to_datetime(gcs_df["charttime"])
    gcs_df["date"] = g_ct.dt.date
    gcs_df["hour"] = g_ct.dt.hour.astype(np.int8)
    for col, vlbl in [
        ("gcs_eyes", "gcs - eye opening"),
        ("gcs_motor", "gcs - motor response"),
        ("gcs_verbal", "gcs - verbal response"),
    ]:
        s = gcs_df[["stay_id", "date", "hour", col]].dropna(subset=[col]).copy()
        s.columns = ["stay_id", "date", "hour", "val"]
        s["val"] = s["val"].astype(np.float64)
        s["vital"] = vlbl
        parts.append(s)
    del gcs_df
    vraw = pd.concat(parts, ignore_index=True)
    del parts

    feat_df = compute_bolton_catch22_features(vraw[["stay_id", "date", "hour", "vital", "val"]])
    feat_cols = [c for c in feat_df.columns if c not in ("stay_id", "date")]
    del vraw

    def assemble_arm(dates_df: pd.DataFrame) -> pd.DataFrame:
        m = dates_df.merge(feat_df, on=["stay_id", "date"], how="inner")
        m = apply_bolton_15_labels(m)
        m["subject_id"] = m["stay_id"].map(stay_to_subj).astype(int)
        return m.sort_values(["stay_id", "date"]).reset_index(drop=True)

    df_A_v20 = assemble_arm(dt_A_v20)
    df_A_v20_hi = assemble_arm(dt_A_v20_hi)
    df_A_hi = assemble_arm(dt_A_hi)
    df_A_hi_cap = assemble_arm(dt_A_hi_cap)
    df_B_hi = assemble_arm(dt_B_hi)
    df_C_hi = assemble_arm(dt_C_hi)
    df_C_hi_nofb = assemble_arm(dt_C_hi_nofb)
    df_A_cb = assemble_arm(dt_A_cb)
    df_B_cb = assemble_arm(dt_B_cb)
    df_C_cb = assemble_arm(dt_C_cb)

    print("\n  [Post-1.5 Stay Counts — IDENTICAL STAGE]", flush=True)
    for lbl, d in [
        ("v2.0-approx A'", df_A_v20), ("v2.0 hi<=2019", df_A_v20_hi),
        ("High-eMAR A'", df_A_hi), ("High-eMAR A'_cap", df_A_hi_cap),
        ("High-eMAR B", df_B_hi), ("High-eMAR C", df_C_hi), ("High-eMAR C_nofb", df_C_hi_nofb),
        ("Cross-Bound A'", df_A_cb), ("Cross-Bound B", df_B_cb), ("Cross-Bound C", df_C_cb),
    ]:
        print(f"    {lbl:18s}: {d['stay_id'].nunique():,d} stays | {d['subject_id'].nunique():,d} pats | {len(d):,d} stay-days | po_flag=1: {int(d['po_flag'].sum()):,d} ({d['po_flag'].mean()*100:.2f}%)", flush=True)

    # 6. Reclassification & switch-date shift tables (saving BOTH pre-1.5 and post-1.5 identically!)
    reclass_rows = []
    for pop, base_pool, sA, sB, sC, dA, dB, dC, sAcap, dAcap, sCnf, dCnf in [
        ("High_eMAR_Strict_ge2017", hi_stays, st_A_hi, st_B_hi, st_C_hi, df_A_hi, df_B_hi, df_C_hi, st_A_hi_cap, df_A_hi_cap, st_C_hi_nofb, df_C_hi_nofb),
        ("Cross_Boundary_lt2017_hi_ge2017", cb_stays, st_A_cb, st_B_cb, st_C_cb, df_A_cb, df_B_cb, df_C_cb, None, None, None, None),
    ]:
        pool = sorted(base_pool)
        st_ac = pairwise_reclass_stats(pool, dA, dC)
        st_ab = pairwise_reclass_stats(pool, dA, dB)
        st_bc = pairwise_reclass_stats(pool, dB, dC)
        eA, eB, eC = set(dA["stay_id"]), set(dB["stay_id"]), set(dC["stay_id"])
        kA = dA[["stay_id", "date", "po_flag"]].rename(columns={"po_flag": "yA"})
        kB = dB[["stay_id", "date", "po_flag"]].rename(columns={"po_flag": "yB"})
        kC = dC[["stay_id", "date", "po_flag"]].rename(columns={"po_flag": "yC"})
        kc = kA.merge(kB, on=["stay_id", "date"]).merge(kC, on=["stay_id", "date"])
        kac = kA.merge(kC, on=["stay_id", "date"])
        row = {
            "population": pop,
            "pool_icu_stays": len(pool),
            "pre15_stays_A": len(sA), "pre15_stays_B": len(sB), "pre15_stays_C": len(sC),
            "pre15_stays_A_outtime_cap": len(sAcap) if sAcap is not None else np.nan,
            "pre15_stays_C_no_fb": len(sCnf) if sCnf is not None else np.nan,
            "n_stays_A": len(eA), "n_stays_B": len(eB), "n_stays_C": len(eC),
            "n_stays_15_A_outtime_cap": int(dAcap["stay_id"].nunique()) if dAcap is not None else np.nan,
            "n_stays_15_C_no_fb": int(dCnf["stay_id"].nunique()) if dCnf is not None else np.nan,
            "stays_A_only_vs_C": st_ac["stays_0_only"],
            "stays_C_only_vs_A": st_ac["stays_1_only"],
            "stays_C_only_vs_B": st_bc["stays_1_only"],
            "stays_B_only_vs_C": st_bc["stays_0_only"],
            "stays_ABC_common": len(eA & eB & eC),
            "common_days_ABC_stays": int(kc["stay_id"].nunique()) if len(kc) else 0,
            "stays_kappa_AC": st_ac["stays_kappa"],
            "stays_kappa_AB": st_ab["stays_kappa"],
            "stays_kappa_BC": st_bc["stays_kappa"],
            "n_sw_stays_A": int(dA.loc[dA["po_flag"] == 1, "stay_id"].nunique()),
            "n_sw_stays_C": int(dC.loc[dC["po_flag"] == 1, "stay_id"].nunique()),
            "n_sw_common_AC": st_ac["n_sw_common"],
            "sw_shift_C_minus_A_mean_d": st_ac["sw_mean_d"],
            "sw_shift_C_minus_A_pct_nonzero": st_ac["sw_pct_nonzero"],
            "sw_shift_C_minus_A_pct_earlier": st_ac["sw_pct_earlier"],
            "sw_shift_C_minus_A_pct_later": st_ac["sw_pct_later"],
            "n_sw_earlier_AC": st_ac["n_sw_earlier"],
            "n_sw_later_AC": st_ac["n_sw_later"],
            "sw_shift_B_minus_A_pct_nonzero": st_ab["sw_pct_nonzero"],
            "common_days_ABC": len(kc),
            "common_days_AC": len(kac),
            "day_A0_C0": int(((kac.yA == 0) & (kac.yC == 0)).sum()),
            "day_A0_C1_earlier_admin_switch": st_ac["day_0_to_1"],
            "day_A1_C0_later_admin_switch": st_ac["day_1_to_0"],
            "day_A1_C1": int(((kac.yA == 1) & (kac.yC == 1)).sum()),
            "day_flip_pct_AC": float((kac.yA != kac.yC).mean() * 100.0) if len(kac) else np.nan,
            "day_kappa_AC": st_ac["day_kappa"],
            "day_kappa_ABC_AC": float(cohen_kappa_score(kc.yA, kc.yC)) if len(kc) else np.nan,
            "day_kappa_ABC_AB": float(cohen_kappa_score(kc.yA, kc.yB)) if len(kc) else np.nan,
            "day_kappa_ABC_BC": float(cohen_kappa_score(kc.yB, kc.yC)) if len(kc) else np.nan,
            "armC_ph_matched_rows": n_ph_matched,
            "armC_ph_entertime_gt_charttime_rows": n_ph_ent_gt_ct,
            "armC_ph_entertime_gt_charttime_pct": pct_ph_ent_gt_ct,
            "armC_heuristic_fb_rows": n_fb,
        }
        if dAcap is not None:
            st_acap_c = pairwise_reclass_stats(pool, dAcap, dC)
            st_a_acap = pairwise_reclass_stats(pool, dA, dAcap)
            row.update({
                "pre15_stays_A_outtime_cap_plus_floor": len(st_A_hi_cap_floor),
                "raw_A_hi_inverted_stoptime_rows": n_ab_raw_inverted,
                "raw_A_hi_outtime_lt_starttime_rows": n_ab_raw_out_lt_st,
                "raw_A_hi_stoptime_gt_outtime_rows": n_ab_raw_en_gt_out,
                "stays_kappa_AcapC": st_acap_c["stays_kappa"],
                "n_sw_common_AcapC": st_acap_c["n_sw_common"],
                "sw_shift_C_minus_Acap_mean_d": st_acap_c["sw_mean_d"],
                "sw_shift_C_minus_Acap_pct_nonzero": st_acap_c["sw_pct_nonzero"],
                "sw_shift_C_minus_Acap_pct_earlier": st_acap_c["sw_pct_earlier"],
                "sw_shift_C_minus_Acap_pct_later": st_acap_c["sw_pct_later"],
                "common_days_AcapC": st_acap_c["common_days"],
                "day_Acap0_C1": st_acap_c["day_0_to_1"],
                "day_Acap1_C0": st_acap_c["day_1_to_0"],
                "stays_kappa_AAcap": st_a_acap["stays_kappa"],
                "sw_shift_Acap_minus_A_pct_nonzero": st_a_acap["sw_pct_nonzero"],
            })
        if dCnf is not None:
            st_a_cnf = pairwise_reclass_stats(pool, dA, dCnf)
            row.update({
                "stays_kappa_ACnofb": st_a_cnf["stays_kappa"],
                "n_sw_common_ACnofb": st_a_cnf["n_sw_common"],
                "sw_shift_Cnofb_minus_A_mean_d": st_a_cnf["sw_mean_d"],
                "sw_shift_Cnofb_minus_A_pct_nonzero": st_a_cnf["sw_pct_nonzero"],
                "sw_shift_Cnofb_minus_A_pct_earlier": st_a_cnf["sw_pct_earlier"],
                "sw_shift_Cnofb_minus_A_pct_later": st_a_cnf["sw_pct_later"],
                "common_days_ACnofb": st_a_cnf["common_days"],
                "day_A0_Cnofb1": st_a_cnf["day_0_to_1"],
                "day_A1_Cnofb0": st_a_cnf["day_1_to_0"],
            })
        reclass_rows.append(row)
    rc_df = pd.DataFrame(reclass_rows)
    rc_df.to_csv(OUT_DIR / "R11_PMC10787786_bolton_reclassification.csv", index=False)
    print("\n=== Reclassification Summary (High-eMAR) ===", flush=True)
    print(rc_df.iloc[0].to_string(), flush=True)

    # 7. Stage 1 Baseline Diagnostic (v2.0-approx Arm A', shared folds, 15ep min-BCE + 50ep max-val-round-AUROC + LightGBM)
    print("\n[Stage 1] Running shared-fold CV on v2.0-approx Arm A'...", flush=True)
    fold_map_v20 = make_shared_subject_folds(df_A_v20["subject_id"].values, n_splits=5, seed=2024)
    oof_v20_bce = run_5fold_oof_shared(df_A_v20, feat_cols, fold_map_v20, device=device, seed=0, mlp_epochs=15, mlp_select="val_bce", run_lgb=True)
    oof_v20_50 = run_5fold_oof_shared(df_A_v20, feat_cols, fold_map_v20, device=device, seed=0, mlp_epochs=50, mlp_select="val_round_auroc", run_lgb=False)

    y_v20 = df_A_v20["po_flag"].values
    m_v20_mlp = metrics_dict(y_v20, oof_v20_bce["mlp"], oof_v20_bce["thr_y_mlp"], oof_v20_bce["thr_10_mlp"])
    m_v20_50 = metrics_dict(y_v20, oof_v20_50["mlp"], oof_v20_50["thr_y_mlp"], oof_v20_50["thr_10_mlp"])
    m_v20_lgb = metrics_dict(y_v20, oof_v20_bce["lgb"], oof_v20_bce["thr_y_lgb"], oof_v20_bce["thr_10_lgb"])

    def _gate_row(model_name, md):
        return {
            "study": "R11_PMC10787786", "stratum": "v2.0_approx_anchor_le_2019", "model": model_name,
            "pre15_stays_v20": len(st_A_v20), "n_stays_15": int(df_A_v20["stay_id"].nunique()),
            "published_stays": 8694, "stay_ratio_pct": df_A_v20["stay_id"].nunique() / 8694.0 * 100.0,
            "pre15_stays_v20_adm_yr_hi_le2019": len(st_A_v20_hi),
            "post15_stays_v20_adm_yr_hi_le2019": int(df_A_v20_hi["stay_id"].nunique()),
            "n_days": len(df_A_v20), "po_rate_pct": float(y_v20.mean() * 100.0),
            "auroc": md["auroc"], "auroc_round05_author_eval": md["auroc_round05"],
            "pred_pos_05_pct": md["pred_pos_05_pct"],
            "bal_acc_youden": md["bal_acc_y"], "bal_acc_fpr10": md["bal_acc_10"],
            "published_auroc_round05_full960": 0.7582185025,
            "published_bal_acc_short_long_holdout": "0.78/0.80",
            "auprc": md["auprc"], "brier": md["brier"], "thr_source": md["thr_source"],
            "pre15_hi_A": len(st_A_hi), "pre15_hi_A_outtime_cap": len(st_A_hi_cap),
            "pre15_hi_C": len(st_C_hi), "pre15_hi_C_no_fb": len(st_C_hi_nofb),
            "post15_hi_A": int(df_A_hi["stay_id"].nunique()),
            "post15_hi_A_outtime_cap": int(df_A_hi_cap["stay_id"].nunique()),
            "post15_hi_C": int(df_C_hi["stay_id"].nunique()),
            "post15_hi_C_no_fb": int(df_C_hi_nofb["stay_id"].nunique()),
        }

    gate_df = pd.DataFrame([
        _gate_row("Model_simplex_960", m_v20_mlp),
        _gate_row("Model_simplex_960_50ep_maxValRoundAUROC", m_v20_50),
        _gate_row("LightGBM_960", m_v20_lgb),
    ])
    gate_df.to_csv(OUT_DIR / "R11_PMC10787786_bolton_baseline_gate.csv", index=False)
    print(f"  Stage 1 Gate (post-1.5 stays={df_A_v20['stay_id'].nunique():,d}; hi<=2019={df_A_v20_hi['stay_id'].nunique():,d}; pub=8,694):", flush=True)
    for _, gr in gate_df.iterrows():
        print(f"    {gr['model']:40s} cont_AUROC={gr['auroc']:.4f} round05={gr['auroc_round05_author_eval']:.4f} (pred1={gr['pred_pos_05_pct']:.1f}%) brier={gr['brier']:.4f}", flush=True)

    # 8. Stage 2: Shared-fold CV on High-eMAR & Cross-Boundary
    res_rows = []
    boot_rows = []

    for pop, dA, dB, dC, dAcap, dCnf in [
        ("High_eMAR_Strict_ge2017", df_A_hi, df_B_hi, df_C_hi, df_A_hi_cap, df_C_hi_nofb),
        ("Cross_Boundary_lt2017_hi_ge2017", df_A_cb, df_B_cb, df_C_cb, None, None),
    ]:
        print(f"\n[Stage 2] {pop}: arm-invariant shared 5-fold CV...", flush=True)
        # Freeze shared subject folds on the FULL population ICU pool (invariant to adding/removing sensitivity arms!)
        pool_stays = hi_stays if pop == "High_eMAR_Strict_ge2017" else cb_stays
        pool_subjs = set(icu_df.loc[icu_df["stay_id"].isin(pool_stays), "subject_id"].astype(int))
        fold_map = make_shared_subject_folds(pool_subjs, n_splits=5, seed=2024)

        oofA = run_5fold_oof_shared(dA, feat_cols, fold_map, device=device, seed=10)
        oofB = run_5fold_oof_shared(dB, feat_cols, fold_map, device=device, seed=10)
        oofC = run_5fold_oof_shared(dC, feat_cols, fold_map, device=device, seed=10)

        # Analysis A: Full rebuild
        for arm_lbl, dd, oo in [("A_prime", dA, oofA), ("B_emar", dB, oofB), ("C_rx2mar", dC, oofC)]:
            y = dd["po_flag"].values
            for mname, mk in [("Model_simplex_960", "mlp"), ("LightGBM_960", "lgb")]:
                md = metrics_dict(y, oo[mk], oo[f"thr_y_{mk}"], oo[f"thr_10_{mk}"])
                res_rows.append({
                    "population": pop, "scope": "AnalysisA_FullRebuild", "model": mname,
                    "train_arm": arm_lbl, "eval_arm": arm_lbl,
                    "n_stays": int(dd["stay_id"].nunique()), "n_subjects": int(dd["subject_id"].nunique()),
                    "n_days": len(dd), "n_pos": int(y.sum()), "pos_rate_pct": float(y.mean() * 100.0),
                    **md,
                })

        # Analysis B1: FullModelOOF merged DIRECTLY on (stay_id, date) — ZERO re-preprocessing!
        a_tbl = attach_oof(dA, oofA, "A")
        b_tbl = attach_oof(dB, oofB, "B").drop(columns=["subject_id"])
        c_tbl = attach_oof(dC, oofC, "C").drop(columns=["subject_id"])
        cmn = a_tbl.merge(b_tbl, on=["stay_id", "date"]).merge(c_tbl, on=["stay_id", "date"]).sort_values(["stay_id", "date"]).reset_index(drop=True)

        if len(cmn) >= 100:
            yA, yB, yC = cmn["y_A"].values, cmn["y_B"].values, cmn["y_C"].values
            subjs_c = cmn["subject_id"].values
            for mname, mk in [("Model_simplex_960", "mlp"), ("LightGBM_960", "lgb")]:
                prA, prB, prC = cmn[f"{mk}_A"].values, cmn[f"{mk}_B"].values, cmn[f"{mk}_C"].values
                tyA, t10A = cmn[f"ty_{mk}_A"].values, cmn[f"t10_{mk}_A"].values
                tyB, t10B = cmn[f"ty_{mk}_B"].values, cmn[f"t10_{mk}_B"].values
                tyC, t10C = cmn[f"ty_{mk}_C"].values, cmn[f"t10_{mk}_C"].values
                # Freeze Arm A's validation-derived thresholds for cross-arm A_on_* contrasts; own-arm for B_on_*/C_on_*?
                # Keep Arm A's frozen thresholds on A_on_* AND B_on_*/C_on_* (all fold-val frozen; reported in thr_source)
                for tr_lbl, ev_lbl, pr, yt, ty, t10 in [
                    ("A_prime", "A_prime", prA, yA, tyA, t10A),
                    ("A_prime", "B_emar", prA, yB, tyA, t10A),
                    ("A_prime", "C_rx2mar", prA, yC, tyA, t10A),
                    ("B_emar", "B_emar", prB, yB, tyA, t10A),
                    ("B_emar", "C_rx2mar", prB, yC, tyA, t10A),
                    ("C_rx2mar", "A_prime", prC, yA, tyA, t10A),
                    ("C_rx2mar", "C_rx2mar", prC, yC, tyA, t10A),
                ]:
                    md = metrics_dict(yt, pr, ty, t10)
                    res_rows.append({
                        "population": pop, "scope": "AnalysisB_CommonABC_FullModelOOF", "model": mname,
                        "train_arm": tr_lbl, "eval_arm": ev_lbl,
                        "n_stays": int(cmn["stay_id"].nunique()), "n_subjects": int(cmn["subject_id"].nunique()),
                        "n_days": len(cmn), "n_pos": int(yt.sum()), "pos_rate_pct": float(yt.mean() * 100.0),
                        **md,
                    })
                for b in paired_cluster_bootstrap_3arm(subjs_c, yA, yB, yC, prA, prB, prC, tyA, t10A, B=1000, seed=42):
                    boot_rows.append({"population": pop, "scope": "AnalysisB_CommonABC_FullModelOOF", "model": mname, **b})

            # Analysis B2: CommonTrained (A', B, C ALL trained on identical common rows, shared folds, FULL-HISTORY ffill!)
            cmn_stays = set(cmn["stay_id"].tolist())
            hist_cmn = feat_df[feat_df["stay_id"].isin(cmn_stays)].sort_values(["stay_id", "date"]).reset_index(drop=True)
            cmn_feat = cmn[["stay_id", "date", "subject_id"]].merge(hist_cmn, on=["stay_id", "date"], how="left")
            cA = cmn_feat.copy(); cA["po_flag"] = yA
            cB = cmn_feat.copy(); cB["po_flag"] = yB
            cC = cmn_feat.copy(); cC["po_flag"] = yC
            coA = run_5fold_oof_shared(cA, feat_cols, fold_map, full_hist_df=hist_cmn, device=device, seed=99)
            coB = run_5fold_oof_shared(cB, feat_cols, fold_map, full_hist_df=hist_cmn, device=device, seed=99)
            coC = run_5fold_oof_shared(cC, feat_cols, fold_map, full_hist_df=hist_cmn, device=device, seed=99)

            for mname, mk in [("Model_simplex_960", "mlp"), ("LightGBM_960", "lgb")]:
                prA, prB, prC = coA[mk], coB[mk], coC[mk]
                tyA, t10A = coA[f"thr_y_{mk}"], coA[f"thr_10_{mk}"]
                for tr_lbl, ev_lbl, pr, yt in [
                    ("A_prime", "A_prime", prA, yA),
                    ("A_prime", "B_emar", prA, yB),
                    ("A_prime", "C_rx2mar", prA, yC),
                    ("B_emar", "B_emar", prB, yB),
                    ("B_emar", "C_rx2mar", prB, yC),
                    ("C_rx2mar", "A_prime", prC, yA),
                    ("C_rx2mar", "C_rx2mar", prC, yC),
                ]:
                    md = metrics_dict(yt, pr, tyA, t10A)
                    res_rows.append({
                        "population": pop, "scope": "AnalysisB_CommonABC_CommonTrained", "model": mname,
                        "train_arm": tr_lbl, "eval_arm": ev_lbl,
                        "n_stays": int(cmn["stay_id"].nunique()), "n_subjects": int(cmn["subject_id"].nunique()),
                        "n_days": len(cmn), "n_pos": int(yt.sum()), "pos_rate_pct": float(yt.mean() * 100.0),
                        **md,
                    })
                for b in paired_cluster_bootstrap_3arm(subjs_c, yA, yB, yC, prA, prB, prC, tyA, t10A, B=1000, seed=42):
                    boot_rows.append({"population": pop, "scope": "AnalysisB_CommonABC_CommonTrained", "model": mname, **b})

        # Sensitivity 1: Outtime-capped A' vs C (same-stage post-1.5, shared folds, direct OOF merge)
        if dAcap is not None:
            print(f"  [Sensitivity] {pop}: A'_outtime_cap full-arm shared-fold CV...", flush=True)
            oofAcap = run_5fold_oof_shared(dAcap, feat_cols, fold_map, device=device, seed=10)
            acap_tbl = attach_oof(dAcap, oofAcap, "Acap")
            cmn_ac = acap_tbl.merge(c_tbl, on=["stay_id", "date"]).sort_values(["stay_id", "date"]).reset_index(drop=True)
            y0, y1 = cmn_ac["y_Acap"].values, cmn_ac["y_C"].values
            ss = cmn_ac["subject_id"].values
            for mname, mk in [("Model_simplex_960", "mlp"), ("LightGBM_960", "lgb")]:
                p0, p1 = cmn_ac[f"{mk}_Acap"].values, cmn_ac[f"{mk}_C"].values
                ty0, t100 = cmn_ac[f"ty_{mk}_Acap"].values, cmn_ac[f"t10_{mk}_Acap"].values
                for tr_lbl, ev_lbl, pr, yt in [
                    ("A_outtime_cap", "A_outtime_cap", p0, y0),
                    ("A_outtime_cap", "C_rx2mar", p0, y1),
                    ("C_rx2mar", "C_rx2mar", p1, y1),
                ]:
                    md = metrics_dict(yt, pr, ty0, t100)
                    res_rows.append({
                        "population": pop, "scope": "Sensitivity_OuttimeCap_CommonAC", "model": mname,
                        "train_arm": tr_lbl, "eval_arm": ev_lbl,
                        "n_stays": int(cmn_ac["stay_id"].nunique()), "n_subjects": int(cmn_ac["subject_id"].nunique()),
                        "n_days": len(cmn_ac), "n_pos": int(yt.sum()), "pos_rate_pct": float(yt.mean() * 100.0),
                        **md,
                    })
                for b in paired_cluster_bootstrap_2arm(ss, y0, y1, p0, p1, ty0, t100, "Acap", "C", B=1000, seed=42):
                    boot_rows.append({"population": pop, "scope": "Sensitivity_OuttimeCap_CommonAC", "model": mname, **b})

        # Sensitivity 2: C without heuristic single-route fallback vs A'
        if dCnf is not None:
            print(f"  [Sensitivity] {pop}: C_no_single_route_fb full-arm shared-fold CV...", flush=True)
            oofCnf = run_5fold_oof_shared(dCnf, feat_cols, fold_map, device=device, seed=10)
            cnf_tbl = attach_oof(dCnf, oofCnf, "Cnf").drop(columns=["subject_id"])
            cmn_anf = a_tbl.merge(cnf_tbl, on=["stay_id", "date"]).sort_values(["stay_id", "date"]).reset_index(drop=True)
            y0, y1 = cmn_anf["y_A"].values, cmn_anf["y_Cnf"].values
            ss = cmn_anf["subject_id"].values
            for mname, mk in [("Model_simplex_960", "mlp"), ("LightGBM_960", "lgb")]:
                p0, p1 = cmn_anf[f"{mk}_A"].values, cmn_anf[f"{mk}_Cnf"].values
                ty0, t100 = cmn_anf[f"ty_{mk}_A"].values, cmn_anf[f"t10_{mk}_A"].values
                for tr_lbl, ev_lbl, pr, yt in [
                    ("A_prime", "A_prime", p0, y0),
                    ("A_prime", "C_no_fb", p0, y1),
                    ("C_no_fb", "C_no_fb", p1, y1),
                ]:
                    md = metrics_dict(yt, pr, ty0, t100)
                    res_rows.append({
                        "population": pop, "scope": "Sensitivity_NoSingleRouteFB_CommonAC", "model": mname,
                        "train_arm": tr_lbl, "eval_arm": ev_lbl,
                        "n_stays": int(cmn_anf["stay_id"].nunique()), "n_subjects": int(cmn_anf["subject_id"].nunique()),
                        "n_days": len(cmn_anf), "n_pos": int(yt.sum()), "pos_rate_pct": float(yt.mean() * 100.0),
                        **md,
                    })
                for b in paired_cluster_bootstrap_2arm(ss, y0, y1, p0, p1, ty0, t100, "A", "Cnf", B=1000, seed=42):
                    boot_rows.append({"population": pop, "scope": "Sensitivity_NoSingleRouteFB_CommonAC", "model": mname, **b})

    res_df = pd.DataFrame(res_rows)
    boot_df = pd.DataFrame(boot_rows)
    res_df.to_csv(OUT_DIR / "R11_PMC10787786_bolton_results.csv", index=False)
    boot_df.to_csv(OUT_DIR / "R11_PMC10787786_bolton_paired_bootstrap.csv", index=False)

    print(f"\n=== KEY RESULTS: High-eMAR Strict >=2017 ===", flush=True)
    hi_r = res_df[res_df["population"] == "High_eMAR_Strict_ge2017"]
    print(hi_r[["scope", "model", "train_arm", "eval_arm", "n_stays", "n_days", "pos_rate_pct", "auroc", "auroc_round05", "brier", "tpr_10", "fpr_10"]].to_string(index=False), flush=True)
    print(f"\n=== KEY BOOTSTRAP CONTRASTS: High-eMAR FullModelOOF ===", flush=True)
    hi_b = boot_df[(boot_df["population"] == "High_eMAR_Strict_ge2017") & (boot_df["scope"].isin(["AnalysisB_CommonABC_FullModelOOF", "Sensitivity_OuttimeCap_CommonAC", "Sensitivity_NoSingleRouteFB_CommonAC"]))]
    print(hi_b[hi_b["model"] == "Model_simplex_960"].to_string(index=False), flush=True)
    print(f"\n[DONE] R11 v2.4 completed in {time.time()-t_start:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
