r"""
rx2mar v2.1.4 Universal 5-Layer Structured Medication Dissection, Route Resolver & Lab Sanitizer.

Architecture (Universal Drug-Agnostic Core L1-L3 + Optional Human-Adjudicated L4 Profiles + L5 Execution):
  - Layer 1 (`classify_clinical_role`): Structured non-therapeutic / circuit / carrier / pre-admission guard
    using `prescriptions.drug_type` (BASE/ADDITIVE), `route` (DIALYS/DWELL/LOCK/Intra-Catheter),
    `emar_detail.administration_type` (IV Flush/TPN), `icu.inputevents.ordercategoryname`
    (16-Pre Admission/Non-ICU, 12-Parenteral Nutrition), NWICU `drug_type` (Medical Supplies/Peritoneal Dialysis),
    and explicit circuit tags (CRRT/Impella/IABP/ECMO/Priming). Runs BEFORE route or ingredient matching!
  - Layer 2 (`resolve_route_category`): Structured enum-first route resolution across MIMIC-IV (Rx/POE/Pharm,
    `emar_detail.route`, `administration_type`, `icu.inputevents.ordercategoryname`) and NWICU (Epic `route` +
    structured therapeutic `drug_type`), with strictly word-bounded formulation fallbacks (`\botic\b`, `\bear\b`,
    `sod(?:ium)?\s+suc(?:c)?`, `iso-?osmotic`, `premix bag`). Unresolved stays honestly `unresolved`!
  - Layer 3 (`DrugSpecV2`, `clean_formulary_token`): Canonical ingredient & salt-form matching.
  - Layer 4 (Optional Human-Adjudicated Clinical Intent Overlays): Transparent JSON rules for high-stakes
    intent splits (e.g., therapeutic IV vs prophylactic SC heparin, bolus KCl vs maintenance fluid KCl).
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple
import json
import re
import numpy as np
import pandas as pd


# ---- Layer 1: Universal Non-Therapeutic / Circuit / Pre-Admission Structured Constants ----
NON_THER_ROUTES = {
    "dialys", "dialysis", "dialysate", "replace", "dwell", "lock", "intra-catheter", "intracatheter",
    "irr", "irrigation", "flush", "cath", "impella", "ecmo", "iabp", "crrt",
}
NON_THER_ADMIN_TYPES = {"iv flush", "tpn", "pacu-only order"}
NON_THER_ICU_ORDERCATS = {"16-pre admission/non-icu", "12-parenteral nutrition"}
BLINDED_STUDY_DRUG_RE = re.compile(
    r"(?:\bstudy[\s\-_]+(?:drug|drig|med(?:ication)?|control|product|protocol|vaccine|agent|arm|bolus|infusion|dose|drip)\b|"
    r"\bblinded[\s\-_]+(?:(?:trial|study|rct|research)[\s\-_]+)?(?:drug|med(?:ication)?|agent|product|arm|infusion|dose)\b|"
    r"\bclinical[\s\-_]+trial[\s\-_]+(?:drug|med(?:ication)?|agent|product)\b|"
    r"\binvestigational\b|(?:\b|^)inv[\s\-_]+(?:\*nf\*[\s\-_]*)?[a-z0-9]|"
    r"^\s*inv\s*$|placeb\w*|plcebo\w*|pacebo\w*|placbo\w*|palcebo\w*)",
    re.I,
)
CIRCUIT_FLUSH_TEXT_RE = re.compile(
    r"(?:\biv\s*flush\b|\bflush\b|\block\b|\bdwell\b|\bdialysate\b|\bdialysis\s+solution\b|"
    r"\bcatheter\s+irrigation\b|\birrigation\b|\bleft\s+ventricle\b|"
    r"crrt|prismasate|acd-?a|sodium\s+citrate\s+4(?:%|\b)|"
    r"machine\s+priming|\bpriming\b|hemodialysis|peritoneal\s+dialysis|impella|\biabp\b|\becmo\b|prefilter|circuit|"
    r"pharmacy\s+to\s+dose|\binsulin\s+pump\b|amnioinfusion|gastric\s+meds|"
    r"medical\s+supplies|gauze|dressing|swab|"
    r"1000\s*(?:u|units?)\s*/\s*500|2000\s*(?:u|units?)\s*/\s*1,?000)",
    re.I,
)
HEPARIN_100U_SYR_RE = re.compile(r"\b100\s*(?:u|units?)(?:\s*/\s*ml)?\s*(?:iv\s*)?syr", re.I)
HEPARIN_10U_FLUSH_RE = re.compile(r"\b10\s*(?:u|units?)\s*/\s*ml\b", re.I)
HEPARIN_FLUSH_CONTEXT_RE = re.compile(r"(?:heparin|lock|flush|catheter|line|port|syr)", re.I)
EMPTY_SYRINGE_RE = re.compile(r"\bempty\s+syringe\b", re.I)
SYRINGE_SUPPLY_RE = re.compile(
    r"(?:pen\s+needle|\bneedle\b|u-?100.*syringe|empty\s+syringe)",
    re.I,
)
NON_IV_NEGATION_RE = re.compile(r"\b(?:non|not|no)[\s\-_]+(?:for[\s\-_]+)?iv\b", re.I)

# ---- Layer 2: Structured Route Dictionaries (Exact Enums FIRST, Word-Bounded Fallbacks LAST!) ----
EXACT_IV_ROUTES = {
    "iv", "iv drip", "ivpb", "pb", "ivp", "iv bolus", "ivpca", "iv sol", "intravenous",
    "iv piggyback", "iv push", "iv infusion", "central line", "peripheral iv",
}
EXACT_SC_ROUTES = {"sc", "sq", "subq", "subcut", "subcutaneous"}
EXACT_ENTERAL_ROUTES = {
    "po", "po/ng", "ng", "og", "oral", "enteral", "peg", "gtube", "jtube",
    "g-tube", "j-tube", "sl", "sublingual", "buccal", "feeding tube", "po/og", "po/gtube",
}
EXACT_IM_ROUTES = {"im", "intramuscular"}
EXACT_LOCAL_ROUTES = {
    "tp", "topical", "pr", "rectal", "ih", "inhalation", "neb", "td", "transdermal",
    "ophth", "ophthalmic", "both eyes", "left eye", "right eye", "ou", "od", "os",
    "otic", "both ears", "left ear", "right ear", "nasal", "nu", "ed", "epidural",
    "id", "intradermal", "mucous membrane", "vaginal", "pv", "intra-articular",
    "intrathecal", "it", "intravitreal", "ip", "intraperitoneal", "intrapleural",
}

ICU_ORDERCAT_IV = {
    "01-drips", "02-fluids (crystalloids)", "03-iv fluid bolus", "04-fluids (colloids)",
    "05-med bolus", "07-blood products", "08-antibiotics (iv)", "10-prophylaxis (iv)",
}
ICU_ORDERCAT_ENTERAL = {
    "09-antibiotics (non iv)", "13-enteral nutrition", "14-oral/gastric intake", "15-supplements",
}
ICU_ORDERCAT_NON_IV_MED = {"06-insulin (non iv)", "11-prophylaxis (non iv)"}

# Safe word-bounded regex fallbacks ONLY used when structured route enums are absent/generic ('Injection')
ROUTE_IV_RE = re.compile(
    r"(?:^iv$|\biv\b|\bivpb\b|\bivp\b|iv\s*drip|intravenous|piggyback|\binfusion\b|\biv\s*sol|"
    r"premix\s*bag|\(premix\)|mini-?\s*bag|iso-?osmotic|sod(?:ium)?\s+suc(?:c)?|\bna\s+suc(?:c)?\b|"
    r"\bin\s+(?:ns|0\.9%|0\.45%|d5w?|water|lr)\b|"
    r"/\s*(?:50|100|150|200|250|500)\s*ml\b|vial\s+to\s+be\s+attached|bolus\s+from\s+(?:iv\s+)?(?:drip|bag))",
    re.I,
)
ROUTE_SC_RE = re.compile(
    r"(?:\bsc\b|\bsq\b|\bsubq\b|\bsubcut\b|subcutaneous|insulin\s+sc|(?<![\d,])5,?000\s*(?:u|units?)\s*/\s*(?:ml|0\.5\s*ml))",
    re.I,
)
ROUTE_ENTERAL_RE = re.compile(
    r"(?:\bpo\b|\boral\b|\bng\b|\bog\b|\bpeg\b|gtube|jtube|\benteral\b|\btablet\b|\bcapsule\b|oral\s+(?:sol\w*|susp\w*|syr\w*)|dose\s*pack|\bdspk\b|\btbtq\b|\bpack\b|packet)",
    re.I,
)
EXPLICIT_ORAL_FORM_RE = re.compile(r"(?:\boral\s+(?:solution|suspension|syrup|liquid|concentrate)\b|\btablet\b|\bcapsule\b|\bpo\b)", re.I)
ROUTE_IM_RE = re.compile(r"(?:\bim\b|intramuscular)", re.I)
# STRICT WORD BOUNDARIES on \botic\b and \bear\b so 'Iso-Osmotic' and 'Clear' NEVER trigger topical_other!
ROUTE_TOPICAL_RE = re.compile(
    r"(?:\btopical\b|\bophth(?:almic)?\b|\beye\b|\beyes\b|\bear\b|\bears\b|\botic\b|\bnasal\b|"
    r"\bcream\b|\boint(?:ment)?\b|\bpatch\b|transderm|\binhal(?:ation)?\b|\bneb(?:ulizer)?\b|"
    r"\brectal\b|\bpr\b|\benema\b|\bintravitreal\b|\bepidural\b)",
    re.I,
)

# Product-description & administration_type fallbacks for multi-route Heparin
HEPARIN_IV_PROD_RE = re.compile(
    r"(?:heparin\s+iv\s+(?:infusion|bolus)|\biv\s+(?:infusion|bolus|drip)\b|(?<![\d,])25,?000\s*(?:u|units?)|(?<![\d,])12,?500\s*(?:u|units?)|(?<![\d,])30,?000\s*(?:u|units?)|"
    r"\biv\s*solp\b|prem[ix]+.*(?:d5w|0\.45|0\.9|nacl)|drip|\binfusion\b|bolus\s*from\s*bag)",
    re.I,
)
HEPARIN_SC_PROD_RE = re.compile(
    r"(?:(?<![\d,])5,?000\s*(?:u|units?)\s*/\s*(?:ml|0\.5\s*ml)|(?<![\d,])7,?500\s*(?:u|units?)|subcut|subq|vial.*(?<![\d,])5,?000|(?<![\d,])5,?000\s*(?:u|units?).*vial|prophylaxis)",
    re.I,
)
HEPARIN_FLUSH_PROD_RE = CIRCUIT_FLUSH_TEXT_RE

# Truncated/noise token filter for full-formulary canonicalizer
FORMULARY_NOISE_TOKENS = {
    "", "bag", "iv", "po", "sc", "sq", "im", "prn", "pacu", "piggyback", "crystalloid",
    "solution", "injection", "tablet", "capsule", "syringe", "vial", "fluid", "water",
    "saline", "nacl", "sodium_chloride", "dextrose", "d5w", "ns", "lr", "lactated_ringer",
    "sterile_water", "blank", "study_drug", "investigational", "placebo", "flush", "lock",
}
TRUNCATED_TYPO_MAP = {
    "vancomyci": "vancomycin",
    "piperacilli": "piperacillin_tazobactam",
    "hepari": "heparin",
    "acetamin": "acetaminophen",
    "acetominophen": "acetaminophen",
    "albut": "albuterol",
    "albute": "albuterol",
    "albuter": "albuterol",
    "albutero": "albuterol",
    "abacav": "abacavir",
    "alendro": "alendronate",
    "amox": "amoxicillin",
    "amphe": "amphetamine",
    "ampheta": "amphetamine",
    "amphetam": "amphetamine",
    "amphetami": "amphetamine",
}


def classify_clinical_role(
    drug_name: Optional[str] = None,
    route_str: Optional[str] = None,
    product_desc: Optional[str] = None,
    drug_type: Optional[str] = None,
    admin_type: Optional[str] = None,
    icu_ordercat: Optional[str] = None,
) -> str:
    """
    Layer 1 — Universal Clinical Role & Non-Therapeutic / Circuit / Pre-Admission Guard.
    Runs BEFORE route or ingredient matching on ANY medication in the hospital formulary!
    Returns one of:
      - 'therapeutic'             : Active patient-directed medication
      - 'blinded_study_drug'      : Blinded RCT / placebo-or-active / investigational study medication
      - 'flush_circuit'           : Line flush, catheter lock/dwell, CRRT/HD/Impella/ECMO/IABP circuit priming
      - 'carrier_tpn_additive'    : IV base diluent, TPN additive, or non-drug supply
      - 'pre_admission'           : ICU Pre-Admission / Non-ICU documentation (not inpatient admin)
    """
    r_low = "" if pd.isna(route_str) else str(route_str).strip().lower()
    dt_low = "" if pd.isna(drug_type) else str(drug_type).strip().lower()
    at_low = "" if pd.isna(admin_type) else str(admin_type).strip().lower()
    oc_low = "" if pd.isna(icu_ordercat) else str(icu_ordercat).strip().lower()
    d_str = "" if pd.isna(drug_name) else str(drug_name).strip()
    p_str = "" if pd.isna(product_desc) else str(product_desc).strip()
    # Split pipe-delimited aggregated metadata (` | TPN`!) so STRING_AGG NEVER defeats exact enum checks!
    r_tokens = {tok.strip() for tok in r_low.split("|") if tok.strip()}
    at_tokens = {tok.strip() for tok in at_low.split("|") if tok.strip()}
    dt_tokens = {tok.strip() for tok in dt_low.split("|") if tok.strip()}
    # Normalize underscores to spaces (preserving '/' for concentration units like '10 U/mL', P0-02!)
    comb = f"{d_str} {p_str} {r_low} {at_low}".strip()
    comb_norm = re.sub(r"_+", " ", comb)

    if oc_low == "16-pre admission/non-icu":
        return "pre_admission"
    if oc_low == "12-parenteral nutrition" or ("tpn" in at_tokens) or ("base" in dt_tokens):
        return "carrier_tpn_additive"
    if BLINDED_STUDY_DRUG_RE.search(comb_norm):
        return "blinded_study_drug"
    if (r_tokens & NON_THER_ROUTES) or (at_tokens & NON_THER_ADMIN_TYPES):
        return "flush_circuit"
    if "medical supplies" in dt_low or "peritoneal dialysis" in dt_low or "dialysate" in dt_low:
        return "flush_circuit"
    if CIRCUIT_FLUSH_TEXT_RE.search(comb_norm):
        return "flush_circuit"
    if HEPARIN_100U_SYR_RE.search(comb_norm) and re.search(r"\bheparin\b", comb_norm, re.I):
        return "flush_circuit"
    if HEPARIN_10U_FLUSH_RE.search(comb_norm) and HEPARIN_FLUSH_CONTEXT_RE.search(comb_norm):
        return "flush_circuit"
    if EMPTY_SYRINGE_RE.search(comb_norm):
        return "flush_circuit"
    if SYRINGE_SUPPLY_RE.search(comb_norm):
        # Narrow U-500 exception ONLY for filled U-500 insulin syringe (NEVER pen needle or empty syringe!)
        if (
            re.search(r"\bu-?500\b", comb_norm, re.I)
            and re.search(r"\binsulin\b", comb_norm, re.I)
            and not re.search(r"\b(?:needle|empty)\b", comb_norm, re.I)
        ):
            return "therapeutic"
        return "flush_circuit"
    return "therapeutic"


def _resolve_route_with_source(
    route_str: Optional[str],
    product_desc: Optional[str] = None,
    drug_name: Optional[str] = None,
    source_is_icu_inputevents: bool = False,
    icu_ordercat: Optional[str] = None,
    drug_type: Optional[str] = None,
    admin_type: Optional[str] = None,
) -> Tuple[str, str]:
    """Internal helper returning `(route_category, branch_provenance)` where branch is 'structured', 'text_fallback', 'quarantine', or 'unresolved'."""
    role = classify_clinical_role(
        drug_name=drug_name, route_str=route_str, product_desc=product_desc,
        drug_type=drug_type, admin_type=admin_type, icu_ordercat=icu_ordercat,
    )
    if role != "therapeutic":
        return role, "quarantine"

    r = "" if pd.isna(route_str) else str(route_str).strip()
    r_low = r.lower()
    p = "" if pd.isna(product_desc) else str(product_desc).strip()
    d = "" if pd.isna(drug_name) else str(drug_name).strip()
    dt_low = "" if pd.isna(drug_type) else str(drug_type).strip().lower()
    at_low = "" if pd.isna(admin_type) else str(admin_type).strip().lower()
    oc_low = "" if pd.isna(icu_ordercat) else str(icu_ordercat).strip().lower()
    combined_prod = f"{d} {p} {at_low}".strip()
    comb_low = combined_prod.lower()

    # Step 2: Structured ICU inputevents `ordercategoryname` (NEVER blindly assume IV when category is missing!)
    if source_is_icu_inputevents:
        if oc_low in ICU_ORDERCAT_ENTERAL:
            return "enteral", "structured"
        if oc_low in ICU_ORDERCAT_NON_IV_MED:
            if "warfarin" in comb_low or "coumadin" in comb_low:
                return "enteral", "structured"
            return "sc", "structured"
        if oc_low in ICU_ORDERCAT_IV:
            return "iv", "structured"

    # Step 3: Exact structured native route enum lookup
    if r_low:
        if r_low in EXACT_LOCAL_ROUTES:
            return "topical_other", "structured"
        if r_low in EXACT_SC_ROUTES:
            return "sc", "structured"
        if r_low in EXACT_IV_ROUTES:
            return "iv", "structured"
        if r_low in EXACT_ENTERAL_ROUTES:
            return "enteral", "structured"
        if r_low in EXACT_IM_ROUTES:
            return "im", "structured"
        # Non-exact route text (skip generic NWICU 'Injection' so Step 4-5 can dissect salt/strength!)
        if r_low != "injection":
            if NON_IV_NEGATION_RE.search(r):
                return "unresolved_ambiguous", "unresolved"
            matched_families = []
            if ROUTE_TOPICAL_RE.search(r):
                matched_families.append("topical_other")
            if ROUTE_SC_RE.search(r):
                matched_families.append("sc")
            if ROUTE_IV_RE.search(r):
                matched_families.append("iv")
            if ROUTE_ENTERAL_RE.search(r):
                matched_families.append("enteral")
            if ROUTE_IM_RE.search(r):
                matched_families.append("im")
            if len(matched_families) > 1:
                return "unresolved_ambiguous", "unresolved"
            if len(matched_families) == 1:
                return matched_families[0], "structured"

    # Step 4: Structured `administration_type` & NWICU therapeutic `drug_type` hints
    if at_low:
        if NON_IV_NEGATION_RE.search(at_low):
            return "unresolved_ambiguous", "unresolved"
        if "transdermal" in at_low or "epidural" in at_low or re.search(r"\bppd\b", at_low):
            return "topical_other", "structured"
        if "insulin sc" in at_low:
            return "sc", "structured"
        if (
            "iv infusion" in at_low or "iv bolus" in at_low or "iv drip" in at_low
            or "medication infusion" in at_low or "iv fluid" in at_low
            or re.search(r"\bpca\b", at_low)
        ):
            return "iv", "structured"
    if dt_low:
        # Strict word boundary on \botic\b so 'Sedative-Hypnotic', 'Antibiotics', 'Antipsychotic' NEVER hit ear drops!
        if re.search(r"\b(?:ophthalmic|otic|dermatological|nasal|inhal\w*)\b", dt_low):
            return "topical_other", "structured"
        if "potassium, oral" in dt_low:
            return "enteral", "structured"
        if "potassium for injection" in dt_low:
            return "iv", "structured"

    # Step 5: Same-event product/salt-form physical fallback
    # Negation guard protects 'Non IV' / 'Not IV' / 'No IV' text in medication/product descriptions (P1-06).
    if NON_IV_NEGATION_RE.search(combined_prod):
        return "unresolved_ambiguous", "unresolved"
    # Explicit oral dosage forms (e.g., 'Oral solution, 1 mg/100 mL') MUST beat generic `/100 ml` IV volume hints!
    if EXPLICIT_ORAL_FORM_RE.search(combined_prod):
        return "enteral", "text_fallback"
    # Explicit topical dosage forms (enema/ophth/cream/oint/patch/neb/inhal/nasal/otic) MUST beat generic `/100 ml` volume hints!
    if "heparin" in comb_low:
        if HEPARIN_IV_PROD_RE.search(combined_prod):
            return "iv", "text_fallback"
        if HEPARIN_SC_PROD_RE.search(combined_prod):
            return "sc", "text_fallback"
    if ROUTE_TOPICAL_RE.search(combined_prod):
        return "topical_other", "text_fallback"
    if ROUTE_IV_RE.search(combined_prod):
        return "iv", "text_fallback"
    if ROUTE_SC_RE.search(combined_prod):
        return "sc", "text_fallback"
    if ROUTE_ENTERAL_RE.search(combined_prod):
        return "enteral", "text_fallback"
    if ROUTE_IM_RE.search(combined_prod):
        return "im", "text_fallback"
    # Step 6: Generic Epic `route == 'Injection'` transparent stratification
    # Multi-intent Heparin (e.g., 1000 U/mL Injection: IV bolus vs catheter lock) -> honestly `unresolved_ambiguous`
    # Other parenteral-only injections (e.g., Furosemide 10 mg/mL Inj Soln) -> transparent `parenteral_unspecified`!
    if r_low == "injection":
        if "heparin" in comb_low:
            return "unresolved_ambiguous", "unresolved"
        return "parenteral_unspecified", "unresolved"
    if r_low:
        return "unresolved_ambiguous", "unresolved"
    return "unresolved_orphan", "unresolved"


def resolve_route_category(
    route_str: Optional[str],
    product_desc: Optional[str] = None,
    drug_name: Optional[str] = None,
    source_is_icu_inputevents: bool = False,
    icu_ordercat: Optional[str] = None,
    drug_type: Optional[str] = None,
    admin_type: Optional[str] = None,
) -> str:
    """Layer 1 + Layer 2 — Universal Structured Route Resolver (structured metadata first, text fallback last)."""
    rt, _ = _resolve_route_with_source(
        route_str=route_str, product_desc=product_desc, drug_name=drug_name,
        source_is_icu_inputevents=source_is_icu_inputevents,
        icu_ordercat=icu_ordercat, drug_type=drug_type, admin_type=admin_type,
    )
    return rt


# ---- Dual-Track Transparent Route Layer (Track 2 Deterministic Single-Route Rescue + Opt-In Clinical Priors) ----
# Track 2A: Strictly single-route inpatient formulations/monographs where blank/missing source route is a
#           documentation omission rather than genuine route ambiguity. Original Track 1 is ALWAYS preserved!
SINGLE_ROUTE_LABEL_MAP: Dict[str, str] = {
    # IV-only inpatient drugs / explicit IV formulations
    "meropenem": "iv",
    "piperacillin-tazobactam": "iv",
    "piperacillin_tazobactam": "iv",
    "acetaminophen_iv": "iv",
    "propofol": "iv",
    "norepinephrine": "iv",
    "albumin_5": "iv",
    "albumin_25": "iv",
    "vasopressin": "iv",
    "esmolol": "iv",
    "remdesivir": "iv",
    "ferric_gluconate": "iv",
    "insulin_for_hyperkalemia": "iv",
    # Enteral/oral-only inpatient drugs / explicit oral formulations
    "vancomycin_oral_liquid": "enteral",
    "metoprolol_succinate_xl": "enteral",
    "pregabalin": "enteral",
    "ondansetron_odt": "enteral",
    "duloxetine_dr": "enteral",
    "duloxetine": "enteral",
    "diltiazem_extended-release": "enteral",
    "nifedipine": "enteral",
    "prazosin": "enteral",
    "oxcarbazepine": "enteral",
    "verapamil_sr": "enteral",
    "nadolol": "enteral",
    "morphine_sr": "enteral",
    "morphine_sulfate_ir": "enteral",
    "oxycodone_sr": "enteral",
    "oxycodone_liquid": "enteral",
    "warfarin": "enteral",
    "apixaban": "enteral",
    "rivaroxaban": "enteral",
    "clopidogrel": "enteral",
    "atorvastatin": "enteral",
    "rosuvastatin_calcium": "enteral",
    "simvastatin": "enteral",
    "pravastatin": "enteral",
    "gabapentin": "enteral",
    "lisinopril": "enteral",
    "amlodipine": "enteral",
    "losartan_potassium": "enteral",
    "valsartan": "enteral",
    "trazodone": "enteral",
    "sertraline": "enteral",
    "senna": "enteral",
    "polyethylene_glycol": "enteral",
    "oxycodone": "enteral",
    "tramadol": "enteral",
    "cephalexin": "enteral",
    "amoxicillin-clavulanic_acid": "enteral",
    "buspirone": "enteral",
    "oxybutynin": "enteral",
    "phenazopyridine": "enteral",
    "aluminum-magnesium_hydrox_-simethicone": "enteral",
    "nitroglycerin_sl": "enteral",
    "glucose_gel": "enteral",
    "cepacol": "enteral",
    "chloraseptic_throat_spray": "enteral",
    "diazepam_-_ciwa_protocol": "enteral",
    # Topical / Ophthalmic / Inhaled / Mucosal / Rectal-only formulations
    "lidocaine_jelly_2": "topical_other",
    "lidocaine_5_patch": "topical_other",
    "lidocaine_viscous_2": "topical_other",
    "artificial_tears": "topical_other",
    "artificial_tears_gel_1": "topical_other",
    "albuterol_inhaler": "topical_other",
    "albuterol_0_083_neb_soln": "topical_other",
    "ipratropium-albuterol_neb": "topical_other",
    "ipratropium_bromide_neb": "topical_other",
    "ipratropium_bromide_mdi": "topical_other",
    "fluticasone_propionate_nasal": "topical_other",
    "fluticasone-salmeterol_diskus": "topical_other",
    "fluticasone_propionate": "topical_other",
    "tiotropium_bromide": "topical_other",
    "latanoprost_0_005_ophth_soln": "topical_other",
    "timolol_maleate_0_5": "topical_other",
    "brimonidine_tartrate_0_15_ophth": "topical_other",
    "dorzolamide_2_/timolol_0_5_ophth": "topical_other",
    "erythromycin_0_5_ophth_oint": "topical_other",
    "prednisolone_acetate_1_ophth_susp": "topical_other",
    "mupirocin_ointment_2": "topical_other",
    "miconazole_powder_2": "topical_other",
    "bacitracin_ointment": "topical_other",
    "dermoplast_spray": "topical_other",
    "sarna_lotion": "topical_other",
    "sodium_chloride_nasal": "topical_other",
    "nicotine_patch": "topical_other",
    "scopolamine_patch": "topical_other",
    "fleet_enema": "topical_other",
}

# Track 2B: Objective Cross-Hospital Inpatient Clinical Priors for generic Epic `route == 'Injection'`
#           (`parenteral_unspecified`), strictly requiring >=90% single-parenteral dominance in MIMIC-IV
#           AND FDA label compatibility (keeping mixed parenteral drugs like octreotide, calcitonin,
#           chlorpromazine, lidocaine, U-100 regular insulin & heparin 1000 U/mL honestly unresolved!).
#           NEVER silently applied unless caller explicitly passes `apply_clinical_priors=True`!
INPATIENT_PAR_UNSPEC_CLINICAL_PRIOR: Dict[str, str] = {
    # >=90% IV among parenteral administrations in MIMIC-IV + FDA IV permitted (26 drugs)
    "fentanyl_citrate": "iv",
    "hydromorphone": "iv",
    "furosemide": "iv",
    "hydralazine": "iv",
    "lorazepam": "iv",
    "midazolam": "iv",
    "bumetanide": "iv",
    "ketorolac": "iv",
    "diazepam": "iv",
    "digoxin": "iv",
    "epinephrine": "iv",
    "naloxone": "iv",
    "fentanyl": "iv",
    "epoetin_alfa": "iv",
    "glycopyrrolate": "iv",
    "gentamicin": "iv",
    "meperidine": "iv",
    "ketamine": "iv",
    "promethazine": "iv",
    "cosyntropin": "iv",
    "tobramycin_sulfate": "iv",
    "fosphenytoin": "iv",
    "ceftazidime": "iv",
    "cefepime": "iv",
    "ampicillin_sodium": "iv",
    "ampicillin-sulbactam": "iv",
    "aztreonam": "iv",
    # >=90% IM among parenteral administrations in MIMIC-IV + FDA IM permitted (1 drug)
    "glucagon": "im",
}

# Dynamically merge the complete FDA-derived single-route dictionary from packaged data/ or configs/
def _load_dualtrack_cfg() -> Optional[dict]:
    from importlib import resources
    pkg_file = None
    try:
        cand = resources.files("rx2mar").joinpath("data", "formulary_atc_dualtrack_v21.json")
        if cand.is_file():
            pkg_file = cand
    except Exception:
        pkg_file = None
    if pkg_file is not None:
        return json.loads(pkg_file.read_text(encoding="utf-8"))
    fallback = Path(__file__).resolve().parents[2] / "configs" / "formulary_atc_dualtrack_v21.json"
    if fallback.exists():
        return json.loads(fallback.read_text(encoding="utf-8"))
    return None


_atc_cfg = _load_dualtrack_cfg()
if _atc_cfg is not None:
    SINGLE_ROUTE_LABEL_MAP.update(_atc_cfg.get("single_route_label_map", {}))


def resolve_route_dual_track(
    route_str: Optional[str],
    product_desc: Optional[str] = None,
    drug_name: Optional[str] = None,
    source_is_icu_inputevents: bool = False,
    icu_ordercat: Optional[str] = None,
    drug_type: Optional[str] = None,
    admin_type: Optional[str] = None,
    canonical_token: Optional[str] = None,
    apply_clinical_priors: bool = False,
) -> Tuple[str, str, str, Optional[str]]:
    """
    Dual-Track Transparent Route Resolver (rx2mar v2.1.0):
      Always preserves BOTH:
        1. `route_raw_observed`: Pure zero-guess Track 1 structured database classification.
        2. `route_resolved_final`: Track 2 resolved route (upgrades ONLY deterministic single-route
           omissions by default, plus optional `apply_clinical_priors=True` for >95% IV Epic injections).
        3. `route_resolution_source`: Audit-trail provenance string in
           {'native_structured', 'single_route_label_inferred', 'clinical_prior_opt_in', 'unresolved'}.
        4. `route_clinical_prior`: Transparent hint (e.g., 'likely_iv') when Track 1 is
           `parenteral_unspecified` and a strong inpatient prior exists; else None.
    """
    raw_rt, branch = _resolve_route_with_source(
        route_str=route_str,
        product_desc=product_desc,
        drug_name=drug_name,
        source_is_icu_inputevents=source_is_icu_inputevents,
        icu_ordercat=icu_ordercat,
        drug_type=drug_type,
        admin_type=admin_type,
    )
    tok = canonical_token or clean_formulary_token(drug_name)
    prior_rt = INPATIENT_PAR_UNSPEC_CLINICAL_PRIOR.get(tok) if tok else None
    prior_hint = f"likely_{prior_rt}" if (raw_rt == "parenteral_unspecified" and prior_rt) else None

    if raw_rt not in {"unresolved_orphan", "parenteral_unspecified", "unresolved_ambiguous"}:
        prov = "text_formulation_fallback" if branch == "text_fallback" else "native_structured"
        return raw_rt, raw_rt, prov, None

    if raw_rt == "unresolved_orphan" and tok and tok in SINGLE_ROUTE_LABEL_MAP:
        return raw_rt, SINGLE_ROUTE_LABEL_MAP[tok], "single_route_label_inferred", prior_hint
    # For generic `parenteral_unspecified` (route=='Injection'), ONLY allow single-route upgrade to a parenteral route!
    if (
        raw_rt == "parenteral_unspecified"
        and tok
        and tok in SINGLE_ROUTE_LABEL_MAP
        and SINGLE_ROUTE_LABEL_MAP[tok] in {"iv", "sc", "im"}
    ):
        return raw_rt, SINGLE_ROUTE_LABEL_MAP[tok], "single_route_label_inferred", prior_hint

    if apply_clinical_priors and raw_rt == "parenteral_unspecified" and prior_rt:
        return raw_rt, prior_rt, "clinical_prior_opt_in", prior_hint

    return raw_rt, raw_rt, "unresolved", prior_hint


def eval_censored_threshold(
    valuenum: pd.Series,
    censor_flag: Optional[pd.Series],
    op: str,
    thresh: float,
) -> pd.Series:
    """
    Censor-aware laboratory threshold comparator (fixes C9 where `>100.0` parsed to 100.0 failed `val > 100`).
      - op == '>':  `val > thresh` OR (`gt_censored` & `val >= thresh`)
      - op == '>=': `val > thresh` OR (`val == thresh` & not `lt_censored`)
      - op == '<':  `val < thresh` OR (`lt_censored` & `val <= thresh`)
      - op == '<=': `val < thresh` OR (`val == thresh` & not `gt_censored`)
    """
    v = pd.to_numeric(valuenum, errors="coerce")
    fl = (
        pd.Series("exact", index=v.index, dtype="object")
        if censor_flag is None
        else censor_flag.fillna("exact").astype(str)
    )
    if op == ">":
        # Never claim an upper-bounded `<X` / `<=X` value is definitely `> thresh`; strict `>=` does NOT prove `>` at equality!
        return ((v > thresh) & ~fl.isin(["lt_censored", "le_censored"])) | ((fl == "gt_censored") & (v >= thresh))
    if op == ">=":
        return (v >= thresh) & ~fl.isin(["lt_censored", "le_censored"])
    if op == "<":
        return ((v < thresh) & ~fl.isin(["gt_censored", "ge_censored"])) | ((fl == "lt_censored") & (v <= thresh))
    if op == "<=":
        return (v <= thresh) & ~fl.isin(["gt_censored", "ge_censored"])
    raise ValueError(f"Unsupported threshold operator: {op!r}")


def sanitize_lab_values(
    valuenum: pd.Series,
    raw_value: Optional[pd.Series] = None,
    plausible_min: float = 0.0,
    plausible_max: float = 1e5,
) -> Tuple[pd.Series, pd.Series]:
    """
    Sanitize EHR laboratory numeric values, explicitly stripping NWICU's 9,999,999 sentinel
    placeholders and flagging censored inequalities ('<', '>') from raw text strings.

    Returns:
        clean_num: float Series with sentinel/out-of-range values set to NaN
        censor_flag: str Series in {'exact', 'gt_censored', 'lt_censored', 'sentinel_invalid', 'missing'}
    """
    num = pd.to_numeric(valuenum, errors="coerce").astype(float)
    flag = pd.Series("exact", index=num.index, dtype="object")

    is_sentinel = num.abs() >= 999_999.0
    if raw_value is not None:
        rv = raw_value.fillna("").astype(str).str.strip()
        is_ge = rv.str.startswith(">=")
        is_le = rv.str.startswith("<=")
        is_gt = rv.str.startswith(">") & ~is_ge
        is_lt = rv.str.startswith("<") & ~is_le
        is_any_c = is_ge | is_le | is_gt | is_lt
        # Parse numeric threshold after '>', '>=', '<', '<=' for BOTH sentinel and missing valuenum (M10)
        parsed_c = pd.to_numeric(rv.str.lstrip("<>=").str.strip(), errors="coerce")
        recover_mask = (is_sentinel | num.isna()) & is_any_c & parsed_c.notna()
        num = np.where(recover_mask, parsed_c, num)
        num = pd.Series(num, index=valuenum.index, dtype=float)
        flag = flag.mask(is_gt, "gt_censored")
        flag = flag.mask(is_ge, "ge_censored")
        flag = flag.mask(is_lt, "lt_censored")
        flag = flag.mask(is_le, "le_censored")
        is_sentinel = is_sentinel & ~is_any_c

    out_of_range = num.notna() & ((num < plausible_min) | (num > plausible_max))
    bad = is_sentinel | out_of_range
    num = num.mask(bad, np.nan)
    flag = flag.mask(bad, "sentinel_invalid")
    flag = flag.mask(num.isna() & (flag == "exact"), "missing")
    return num, flag


HEMOLYSIS_POS_RE = re.compile(r"hemol[yz]", re.I)
HEMOLYSIS_NEG_RE = re.compile(
    r"(not[- ]+hemol[yz]|no\s+(?:evidence\s+of\s+)?hemol[yz]|non-?hemol[yz]|without\s+(?:evidence\s+of\s+)?hemol|"
    r"hemol[yz]\w*\s+(?:is\s+|was\s+)?not\s+(?:detected|present|seen|observed|noted)|"
    r"negative\s+for\s+hemol[yz]|"
    r"qns\s+to\s+(?:check|verify)\s+(?:for\s+)?hemol|"
    r"unable\s+to\s+(?:check|verify)\s+(?:for\s+)?hemol)",
    re.I,
)


def is_hemolyzed_comment(comment: Optional[str]) -> bool:
    """
    Sentence-level negation-aware hemolysis detector for laboratory comments (e.g., MIMIC-IV K+).
    Preserves verified non-hemolyzed specimens (`specimen not hemolyzed`, `hemolysis not detected`,
    `no hemolysis present`, `no evidence of hemolysis`, `qns to check hemolysis`) while flagging genuinely
    hemolyzed specimens even inside mixed comments (`not hemolyzed on repeat; initial grossly hemolyzed`).
    """
    if comment is None or pd.isna(comment):
        return False
    txt = str(comment).strip()
    if not txt or not HEMOLYSIS_POS_RE.search(txt):
        return False
    for clause in re.split(r"[.;!\n,]+", txt):
        c = clause.strip()
        if not c or not HEMOLYSIS_POS_RE.search(c):
            continue
        if not HEMOLYSIS_NEG_RE.search(c):
            return True
    return False


def select_as_of_route(
    admin_time: pd.Timestamp | float,
    direct_route: Optional[str],
    fallback_candidates: Sequence[Tuple[Optional[str], Optional[pd.Timestamp | float]]],
) -> Optional[str]:
    """
    Strictly causal `as-of` route resolver: returns `direct_route` if non-empty & non-NaN,
    otherwise selects the first non-empty fallback route whose timestamp satisfies
    `source_time <= admin_time`. Future-dated POE/pharmacy records are NEVER used.
    """
    if direct_route is not None and not pd.isna(direct_route) and str(direct_route).strip():
        return str(direct_route).strip()
    for rt, src_time in fallback_candidates:
        if rt is None or pd.isna(rt) or not str(rt).strip():
            continue
        if src_time is None or pd.isna(src_time) or pd.isna(admin_time):
            continue
        if src_time <= admin_time:
            return str(rt).strip()
    return None


@dataclass(frozen=True)
class DrugSpecV2:
    name: str
    role: str
    include_regex: str
    exclude_regex: Optional[str] = None
    required_route: str = "any_systemic"
    allowed_routes_regex: Optional[str] = None

    def match_with_route_status(
        self,
        drug_names: pd.Series,
        routes: Optional[pd.Series] = None,
        product_descs: Optional[pd.Series] = None,
        is_icu_input: Optional[pd.Series] = None,
        icu_ordercats: Optional[pd.Series] = None,
        drug_types: Optional[pd.Series] = None,
        admin_types: Optional[pd.Series] = None,
        use_dual_track: bool = False,
        apply_clinical_priors: bool = False,
    ) -> Tuple[pd.Series, pd.Series]:
        """
        Universal Layer 1 + Layer 2 + Layer 3 + optional Layer 4 matcher.
        Returns (matched_mask, route_status) where:
          - Layer 1 non-therapeutic roles ('flush_circuit', 'carrier_tpn_additive', 'pre_admission')
            are ALWAYS excluded regardless of drug name!
          - `exclude_regex` checks BOTH `drug_name` AND `product_desc` so maintenance fluids / non-target
            strengths recorded in `prod_strength` / `product_description` are cleanly excluded!
          - Layer 2 structured route status MUST satisfy `required_route` when != 'any_systemic'.
          - Unresolved routes are NEVER silently coerced into IV/SC/enteral unless `use_dual_track=True`!
        """
        valid_req = {"any_systemic", "iv", "sc", "enteral", "im"}
        if self.required_route not in valid_req:
            raise ValueError(f"Unknown required_route {self.required_route!r} on DrugSpecV2({self.name!r})")

        s = drug_names.fillna("").astype(str)
        idx = drug_names.index
        r_ser = routes if routes is not None else pd.Series("", index=idx)
        p_ser = product_descs if product_descs is not None else pd.Series("", index=idx)
        i_ser = is_icu_input if is_icu_input is not None else pd.Series(False, index=idx)
        oc_ser = icu_ordercats if icu_ordercats is not None else pd.Series("", index=idx)
        dt_ser = drug_types if drug_types is not None else pd.Series("", index=idx)
        at_ser = admin_types if admin_types is not None else pd.Series("", index=idx)

        ing = s.str.contains(self.include_regex, case=False, regex=True)
        if self.exclude_regex:
            excl_txt = s + " " + p_ser.fillna("").astype(str)
            ing &= ~excl_txt.str.contains(self.exclude_regex, case=False, regex=True)

        route_status = pd.Series("not_evaluated", index=idx, dtype="object")
        if not ing.any():
            return ing, route_status

        pos_idx = np.flatnonzero(ing.to_numpy())
        r_arr = r_ser.to_numpy()
        p_arr = p_ser.to_numpy()
        s_arr = s.to_numpy()
        i_arr = i_ser.to_numpy()
        oc_arr = oc_ser.to_numpy()
        dt_arr = dt_ser.to_numpy()
        at_arr = at_ser.to_numpy()
        rs_arr = route_status.to_numpy(copy=True)
        if use_dual_track:
            for pos in pos_idx:
                rs_arr[pos] = resolve_route_dual_track(
                    r_arr[pos], p_arr[pos], s_arr[pos], bool(i_arr[pos]),
                    icu_ordercat=oc_arr[pos], drug_type=dt_arr[pos], admin_type=at_arr[pos],
                    apply_clinical_priors=apply_clinical_priors,
                )[1]
        else:
            for pos in pos_idx:
                rs_arr[pos] = resolve_route_category(
                    r_arr[pos], p_arr[pos], s_arr[pos], bool(i_arr[pos]),
                    icu_ordercat=oc_arr[pos], drug_type=dt_arr[pos], admin_type=at_arr[pos],
                )
        route_status = pd.Series(rs_arr, index=idx, dtype="object")

        non_ther = {"topical_other", "flush_circuit", "carrier_tpn_additive", "pre_admission", "blinded_study_drug"}
        if self.required_route == "any_systemic":
            ok_route = ~route_status.isin(non_ther)
        elif self.required_route == "iv":
            ok_route = route_status == "iv"
        elif self.required_route == "sc":
            ok_route = route_status == "sc"
        elif self.required_route == "enteral":
            ok_route = route_status == "enteral"
        elif self.required_route == "im":
            ok_route = route_status == "im"
        else:
            raise ValueError(f"Unsupported required_route: {self.required_route!r}")

        # Enforce DrugSpecV2.allowed_routes_regex when specified (closes P1-07!)
        if self.allowed_routes_regex:
            allowed_re = re.compile(self.allowed_routes_regex, re.I)
            resolved_sys = {"iv", "sc", "enteral", "im"}
            ok_allowed = np.zeros(len(s_arr), dtype=bool)
            for pos in pos_idx:
                rs_v = str(rs_arr[pos]) if pd.notna(rs_arr[pos]) else ""
                raw_v = str(r_arr[pos]) if pd.notna(r_arr[pos]) else ""
                ok_allowed[pos] = bool(allowed_re.search(rs_v)) or (
                    rs_v in resolved_sys and bool(allowed_re.search(raw_v))
                )
            ok_route = ok_route & pd.Series(ok_allowed, index=idx, dtype=bool)

        return (ing & ok_route), route_status


class DrugOntologyV2:
    """Loaded v2.0 showcase & supplementary ontology plus verified vendor eMAR taxonomy."""

    def __init__(self, raw: Dict) -> None:
        self.raw = raw
        self.version: str = raw.get("version", "2.1.4")
        self.drugs: Dict[str, DrugSpecV2] = {}
        for section in ("showcase_drugs", "supplementary_icu_probes"):
            for key, cfg in raw.get(section, {}).items():
                inc_re = cfg["include_regex"]
                exc_re = cfg.get("exclude_regex")
                # v2.1.4 runtime lexical/numeric boundary hardening for KCl without altering locked drug_ontology_v2.json (P1-07)
                if key == "potassium_chloride_replacement":
                    inc_re = inc_re.replace(
                        "k-?dur|klor-?con|micro-?k|k-?tab",
                        r"\bk-?dur\b|\bklor-?con\b|\bmicro-?k\b|\bk-?tab\b",
                    )
                    if exc_re:
                        exc_re = exc_re.replace(
                            r"(?:20|40)\s*meq",
                            r"(?<!\d)(?:20|40)\s*meq",
                        ).replace(
                            r"(?:10|20|30|40)\s*meq",
                            r"(?<!\d)(?:10|20|30|40)\s*meq",
                        )
                self.drugs[key] = DrugSpecV2(
                    name=key,
                    role=cfg.get("role", section),
                    include_regex=inc_re,
                    exclude_regex=exc_re,
                    required_route=cfg.get("required_route", "any_systemic"),
                    allowed_routes_regex=cfg.get("allowed_routes_regex"),
                )
        self.showcase_keys = list(raw.get("showcase_drugs", {}).keys())
        self.supp_keys = list(raw.get("supplementary_icu_probes", {}).keys())

        tax = raw["event_txt_taxonomy"]
        self.mimic_given: Set[str] = set(tax["mimic4"]["given_bolus_or_start"])
        self.mimic_infusion_cont: Set[str] = set(tax["mimic4"]["infusion_continuation"])
        self.mimic_not_given: Set[str] = set(tax["mimic4"]["explicit_not_given"])
        self.mimic_stopped_paused: Set[str] = set(tax["mimic4"].get("infusion_stopped_or_paused", []))
        self.mimic_noise: Set[str] = set(tax["mimic4"]["flush_or_non_admin_noise"])
        self.nwicu_given: Set[str] = set(tax["nwicu"]["given_bolus_or_start"])
        self.nwicu_given_incl_confirmed: Set[str] = set(
            tax["nwicu"].get("given_sensitivity_incl_confirmed", ["Applied", "Confirmed"])
        )
        self.nwicu_not_given: Set[str] = set(tax["nwicu"]["explicit_not_given"])

    @classmethod
    def from_file(cls, path: str | Path) -> "DrugOntologyV2":
        with open(Path(path), "r", encoding="utf-8") as f:
            return cls(json.load(f))

    def combined_include_regex(self, drug_keys: Optional[List[str]] = None) -> str:
        keys = drug_keys or list(self.drugs.keys())
        return "|".join(f"(?:{self.drugs[k].include_regex})" for k in keys)


def clean_formulary_token(raw_label: Optional[str]) -> Optional[str]:
    """Normalize raw medication strings into adjudicated candidate canonical labels, dropping noise/typos."""
    if raw_label is None or pd.isna(raw_label):
        return None
    s = str(raw_label).strip().lower()
    if not s or len(s) < 3:
        return None
    # Strip leading symbols/brackets, dosage tokens, and standalone trailing route suffixes ('Heparin IV' -> 'heparin')
    s = re.sub(r"^\*+\s*", "", s)
    s = re.sub(r"\([^)]*\)", " ", s)
    s = re.split(r"\b\d+(?:\.\d+)?\s*(?:mg|mcg|g|gm|ml|meq|unit|units|%|mmol|hr)\b", s)[0]
    s = re.sub(r"\s+(?:iv|ivpb|ivp|po|sc|sq|subq|subcut|im|oral)\s*$", "", s.strip(), flags=re.I)
    s = re.sub(r"[^a-z0-9/\-\s]", " ", s)
    tok = re.sub(r"\s+", "_", s.strip()).strip("_-/")
    if not tok or tok in FORMULARY_NOISE_TOKENS:
        return None
    if tok in TRUNCATED_TYPO_MAP:
        return TRUNCATED_TYPO_MAP[tok]
    first_word = tok.split("_")[0]
    if first_word in FORMULARY_NOISE_TOKENS:
        return None
    if first_word in TRUNCATED_TYPO_MAP:
        return TRUNCATED_TYPO_MAP[first_word]
    return tok


BUNDLED_ASSET_SHA256_LF: Dict[str, str] = {
    "drug_ontology_v2.json": "ebca22455b685d35d57cbb6ee973dafc9c9d7445b9491192699f3e8cc7654714",
    "formulary_atc_dualtrack_v21.json": "19316cdcea2f7464b59d9387e031b5d514fc251df7d9871407200ad7713c0709",
    "formulary_risk_atlas_v214.csv": "8af51f307dd6cf479cd219604719bfcbb1f580564bb7b3a218d2e109a0fc038c",
}


def verify_bundled_assets() -> Dict[str, Dict[str, object]]:
    """Runtime LF-normalized SHA-256 verification of all bundled rx2mar ontology, ATC, and atlas assets."""
    from importlib import resources
    report: Dict[str, Dict[str, object]] = {}
    for fname, expected in BUNDLED_ASSET_SHA256_LF.items():
        raw_bytes: Optional[bytes] = None
        src = ""
        try:
            pkg_file = resources.files("rx2mar").joinpath("data", fname)
            if pkg_file.is_file():
                raw_bytes = pkg_file.read_bytes()
                src = "package_data"
        except Exception:
            pass
        if raw_bytes is None:
            fb = Path(__file__).resolve().parents[2] / "configs" / fname
            if fb.exists():
                raw_bytes = fb.read_bytes()
                src = "configs_fallback"
        if raw_bytes is None:
            report[fname] = {"ok": False, "source": "missing", "sha256_lf": None, "expected": expected}
            continue
        norm_bytes = raw_bytes.replace(b"\r\n", b"\n")
        got = hashlib.sha256(norm_bytes).hexdigest()
        report[fname] = {"ok": got == expected, "source": src, "sha256_lf": got, "expected": expected}
    return report
