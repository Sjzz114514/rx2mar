"""
rx2mar v2.0 — 100% Full-Formulary Raw-Database Medication Provenance Scan
Directly queries RAW PostgreSQL (MIMIC-IV v3.1, TRUE adm_yr_lo >= 2017, N=152,395 adms / 82,976 unique patients)
and RAW NWICU v0.1.0 CSVs (N=56,542 adms / 25,177 unique patients) in clean half-open window [-6h, +24h).

Key methodological guarantees:
1. 100% full-formulary coverage (N >= 1 saved in Supplementary Table S1; zero hand-picked ceiling!).
2. Fixes string-normalization edge cases identified during code audit:
   - Preserves Fentanyl/Sildenafil/Caffeine Citrate while excluding CRRT citrate anticoagulation/potassium citrate
   - Word-bounded \\block\\b (never drops Beta Blocker)
   - Explicit multi-ingredient combo handling (Oxycodone-Acetaminophen, Ipratropium-Albuterol, etc.)
   - Route separation for route-critical drugs (Heparin IV therapeutic vs SubQ prophylactic vs Ambiguous Injection;
     Vancomycin IV vs Oral; KCl replacement vs maintenance IV premix fluids)
   - Uses `poe_detail.Route` + `pharmacy.route` + `prescriptions.route` (zero future +48h leakage!)
   - Preserves ALL 6 raw switches + translates into our 5 mutually exclusive clinical provenance states
3. Exact mathematical precision thresholds on UNIQUE PATIENTS (handling repeat admissions cleanly):
   - Primary high-precision floor: min(n_pat_rx, n_pat_admin) >= 1,068 (worst-case 95% CI <= +/-3.0%)
   - Cross-database standard floor: min(n_pat_rx, n_pat_admin) >= 385  (worst-case 95% CI <= +/-5.0%)
"""

from __future__ import annotations
import os

import json
import re
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import psycopg2
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler

OUT = Path(os.environ.get("RX2MAR_ROOT", Path(__file__).resolve().parents[1])) / "outputs/v2_formulary"
OUT.mkdir(parents=True, exist_ok=True)
NW_DIR = Path(os.environ.get("NWICU_DATA_DIR", "data/nwicu"))

MIMIC_GIVEN_EVENTS = (
    "Administered",
    "Started",
    "Applied",
    "Delayed Administered",
    "Delayed Started",
    "Administered in Other Location",
    "Partial Administered",
    "Restarted",
    "Infusion Complete",
    "New Bag",
)
MIMIC_EXPLICIT_NG = (
    "Not Given",
    "Not Given per Sliding Scale",
    "Hold Dose",
    "Delayed Not Given",
    "Not Started",
    "Not Applied",
)

# ------------------------------------------------------------------------------
# 1. Non-drug carrier fluids / flushes / medical supplies / topical-only exclusion
# ------------------------------------------------------------------------------
NON_DRUG_OR_CARRIER_PAT = re.compile(
    r"("
    r"^\s*(?:0\.9%|0\.45%|0\.225%|ns\b|normal saline|sodium chloride\s*(?:0\.9|0\.45|flush|nasal|irrig|inhal|neb)|"
    r"dextrose\s*(?:5|10|50)?%|5%\s*dextrose|d5w\b|d5\s*1/2|d5\s*0\.45|d5ns|d5lr|d10w|lactated ringer|ringer|"
    r"sterile water|water\b|sw\b|iso-osmotic|plasma-?lyte|normosol|bag\b|vial\b|ivpb\b|syringe\b|"
    r"sodium chloride\s+0\.9%|sodium chloride\s+0\.45%)"
    r"|\b(?:flush|lock|dwell|irrigat\w*|catheter\s+lock|insulin\s+syringe|pen\s+needle|pump\s+supply|"
    r"empty\s+bag|iv\s+tubing|swab|dressing|prep\s+pad|alcohol\s+pad|lubricant|artificial\s+tears|"
    r"petroleum|petrolatum|chlorhexidine|mouthwash|shampoo|lotion|soap|sunscreen|toothpaste|"
    r"dialysate|crrt|prismasate|phoslo|acd-a|citrate\s+dextrose|impella|iabp|hemodialysis|"
    r"cholestyramine|psyllium|metamucil|aspartame|ensure|glucerna|jevity|osmolite|nepro|peptamen|tube\s+feed|"
    r"tpn|parenteral\s+nutrition|fat\s+emulsion|intralipid|clinimix|amino\s+acid)\b"
    r")",
    re.I,
)

# Exclude clearly non-systemic topical / ophthalmic / otic formulations (keeping transdermal systemic patches!)
LOCAL_NON_SYSTEMIC_PAT = re.compile(
    r"\b(ophth\w*|optic|otic|ear\s+drop|eye\s+drop|topical|cream|ointment|oint|gel\b|foam|vaginal|rectal\s+cream|enema)\b",
    re.I,
)
SYSTEMIC_PATCH_ALLOW = re.compile(r"\b(fentanyl|nitroglycerin|lidocaine|clonidine|nicotine|scopolamine|rivastigmine|buprenorphine)\b", re.I)

# Known multi-ingredient fixed combinations (preserve explicitly so first-match never drops second ingredient!)
COMBO_RULES = [
    (re.compile(r"(oxycodone.*acetaminophen|acetaminophen.*oxycodone|percocet)", re.I), "oxycodone_acetaminophen"),
    (re.compile(r"(hydrocodone.*acetaminophen|acetaminophen.*hydrocodone|norco|vicodin)", re.I), "hydrocodone_acetaminophen"),
    (re.compile(r"(ipratropium.*albuterol|albuterol.*ipratropium|duoneb|combivent)", re.I), "ipratropium_albuterol"),
    (re.compile(r"(piperacillin.*tazobactam|zosyn)", re.I), "piperacillin_tazobactam"),
    (re.compile(r"(ampicillin.*sulbactam|unasyn)", re.I), "ampicillin_sulbactam"),
    (re.compile(r"(amoxicillin.*clavulan|augmentin)", re.I), "amoxicillin_clavulanate"),
    (re.compile(r"(sulfamethoxazole.*trimethoprim|trimethoprim.*sulfamethoxazole|bactrim|septra)", re.I), "tmp_smx"),
    (re.compile(r"(lidocaine.*epinephrine|epinephrine.*lidocaine)", re.I), "lidocaine_epinephrine"),
    (re.compile(r"(sacubitril.*valsartan|entresto)", re.I), "sacubitril_valsartan"),
    (re.compile(r"(fluticasone.*salmeterol|advair|wixela)", re.I), "fluticasone_salmeterol"),
    (re.compile(r"(budesonide.*formoterol|symbicort)", re.I), "budesonide_formoterol"),
    (re.compile(r"(carbidopa.*levodopa|levodopa.*carbidopa|sinemet)", re.I), "carbidopa_levodopa"),
    (re.compile(r"(senna.*docusate|docusate.*senna|senokot-s)", re.I), "senna_docusate"),
    (re.compile(r"(potassium.*sodium\s+phosphate|sodium.*potassium\s+phosphate|k-phos|neutr?a-?phos)", re.I), "potassium_sodium_phosphate"),
]

# Curated high-priority canonical brand/alias normalizations (checked after combos)
CURATED_ALIASES = [
    (re.compile(r"\b(insulin|humalog|novolog|lantus|glargine|lispro|detemir|levemir|humulin|novolin|degludec|tresiba|toujeo|basaglar|admelog|aspart)\b", re.I), "insulin"),
    (re.compile(r"\b(acetaminophen|tylenol|paracetamol|ofirmev)\b", re.I), "acetaminophen"),
    (re.compile(r"\b(furosemide|lasix)\b", re.I), "furosemide"),
    (re.compile(r"\b(enoxaparin|lovenox)\b", re.I), "enoxaparin"),
    (re.compile(r"\b(warfarin|coumadin|jantoven)\b", re.I), "warfarin"),
    (re.compile(r"\b(apixaban|eliquis)\b", re.I), "apixaban"),
    (re.compile(r"\b(rivaroxaban|xarelto)\b", re.I), "rivaroxaban"),
    (re.compile(r"\b(dabigatran|pradaxa)\b", re.I), "dabigatran"),
    (re.compile(r"\b(argatroban)\b", re.I), "argatroban"),
    (re.compile(r"\b(bivalirudin|angiomax)\b", re.I), "bivalirudin"),
    (re.compile(r"\b(aspirin|ecotrin)\b", re.I), "aspirin"),
    (re.compile(r"\b(clopidogrel|plavix)\b", re.I), "clopidogrel"),
    (re.compile(r"\b(ticagrelor|brilinta)\b", re.I), "ticagrelor"),
    (re.compile(r"\b(atorvastatin|lipitor)\b", re.I), "atorvastatin"),
    (re.compile(r"\b(rosuvastatin|crestor)\b", re.I), "rosuvastatin"),
    (re.compile(r"\b(simvastatin|zocor)\b", re.I), "simvastatin"),
    (re.compile(r"\b(pravastatin|pravachol)\b", re.I), "pravastatin"),
    (re.compile(r"\b(norepinephrine|levophed)\b", re.I), "norepinephrine"),
    (re.compile(r"\b(phenylephrine|neo-synephrine)\b", re.I), "phenylephrine"),
    (re.compile(r"\b(epinephrine|adrenalin)\b", re.I), "epinephrine"),
    (re.compile(r"\b(vasopressin|vasostrict)\b", re.I), "vasopressin"),
    (re.compile(r"\b(dopamine)\b", re.I), "dopamine"),
    (re.compile(r"\b(dobutamine)\b", re.I), "dobutamine"),
    (re.compile(r"\b(milrinone)\b", re.I), "milrinone"),
    (re.compile(r"\b(propofol|diprivan)\b", re.I), "propofol"),
    (re.compile(r"\b(dexmedetomidine|precedex)\b", re.I), "dexmedetomidine"),
    (re.compile(r"\b(midazolam|versed)\b", re.I), "midazolam"),
    (re.compile(r"\b(lorazepam|ativan)\b", re.I), "lorazepam"),
    (re.compile(r"\b(fentanyl|sublimaze|duragesic)\b", re.I), "fentanyl"),
    (re.compile(r"\b(hydromorphone|dilaudid)\b", re.I), "hydromorphone"),
    (re.compile(r"\b(morphine)\b", re.I), "morphine"),
    (re.compile(r"\b(oxycodone|roxicodone|oxycontin)\b", re.I), "oxycodone"),
    (re.compile(r"\b(tramadol|ultram)\b", re.I), "tramadol"),
    (re.compile(r"\b(ketamine|ketalar)\b", re.I), "ketamine"),
    (re.compile(r"\b(ondansetron|zofran)\b", re.I), "ondansetron"),
    (re.compile(r"\b(metoclopramide|reglan)\b", re.I), "metoclopramide"),
    (re.compile(r"\b(haloperidol|haldol)\b", re.I), "haloperidol"),
    (re.compile(r"\b(quetiapine|seroquel)\b", re.I), "quetiapine"),
    (re.compile(r"\b(olanzapine|zyprexa)\b", re.I), "olanzapine"),
    (re.compile(r"\b(pantoprazole|protonix)\b", re.I), "pantoprazole"),
    (re.compile(r"\b(omeprazole|prilosec)\b", re.I), "omeprazole"),
    (re.compile(r"\b(famotidine|pepcid)\b", re.I), "famotidine"),
    (re.compile(r"\b(cefepime|maxipime)\b", re.I), "cefepime"),
    (re.compile(r"\b(ceftriaxone|rocephin)\b", re.I), "ceftriaxone"),
    (re.compile(r"\b(cefazolin|ancef)\b", re.I), "cefazolin"),
    (re.compile(r"\b(meropenem|merrem)\b", re.I), "meropenem"),
    (re.compile(r"\b(metronidazole|flagyl)\b", re.I), "metronidazole"),
    (re.compile(r"\b(azithromycin|zithromax)\b", re.I), "azithromycin"),
    (re.compile(r"\b(levofloxacin|levaquin)\b", re.I), "levofloxacin"),
    (re.compile(r"\b(ciprofloxacin|cipro)\b", re.I), "ciprofloxacin"),
    (re.compile(r"\b(doxycycline)\b", re.I), "doxycycline"),
    (re.compile(r"\b(linezolid|zyvox)\b", re.I), "linezolid"),
    (re.compile(r"\b(daptomycin|cubicin)\b", re.I), "daptomycin"),
    (re.compile(r"\b(micafungin|mycamine)\b", re.I), "micafungin"),
    (re.compile(r"\b(fluconazole|diflucan)\b", re.I), "fluconazole"),
    (re.compile(r"\b(acyclovir)\b", re.I), "acyclovir"),
    (re.compile(r"\b(methylprednisolone|solu-medrol|medrol)\b", re.I), "methylprednisolone"),
    (re.compile(r"\b(hydrocortisone|solu-cortef)\b", re.I), "hydrocortisone"),
    (re.compile(r"\b(dexamethasone|decadron)\b", re.I), "dexamethasone"),
    (re.compile(r"\b(prednisone)\b", re.I), "prednisone"),
    (re.compile(r"\b(fludrocortisone)\b", re.I), "fludrocortisone"),
    (re.compile(r"\b(magnesium sulfate)\b", re.I), "magnesium_sulfate"),
    (re.compile(r"\b(calcium gluconate)\b", re.I), "calcium_gluconate"),
    (re.compile(r"\b(calcium chloride)\b", re.I), "calcium_chloride"),
    (re.compile(r"\b(sodium bicarbonate)\b", re.I), "sodium_bicarbonate"),
    (re.compile(r"\b(potassium phosphate|potassium phosphates)\b", re.I), "potassium_phosphate"),
    (re.compile(r"\b(sodium phosphate|sodium phosphates)\b", re.I), "sodium_phosphate"),
    (re.compile(r"\b(senna|sennosides|senokot)\b", re.I), "senna"),
    (re.compile(r"\b(docusate|colace)\b", re.I), "docusate"),
    (re.compile(r"\b(polyethylene glycol|miralax|golytely)\b", re.I), "polyethylene_glycol"),
    (re.compile(r"\b(bisacodyl|dulcolax)\b", re.I), "bisacodyl"),
    (re.compile(r"\b(lactulose)\b", re.I), "lactulose"),
    (re.compile(r"\b(metoprolol|lopressor|toprol)\b", re.I), "metoprolol"),
    (re.compile(r"\b(carvedilol|coreg)\b", re.I), "carvedilol"),
    (re.compile(r"\b(labetalol)\b", re.I), "labetalol"),
    (re.compile(r"\b(esmolol|brevibloc)\b", re.I), "esmolol"),
    (re.compile(r"\b(hydralazine)\b", re.I), "hydralazine"),
    (re.compile(r"\b(amlodipine|norvasc)\b", re.I), "amlodipine"),
    (re.compile(r"\b(nicardipine|cardene)\b", re.I), "nicardipine"),
    (re.compile(r"\b(clevidipine)\b", re.I), "clevidipine"),
    (re.compile(r"\b(diltiazem|cardizem)\b", re.I), "diltiazem"),
    (re.compile(r"\b(lisinopril)\b", re.I), "lisinopril"),
    (re.compile(r"\b(losartan|cozaar)\b", re.I), "losartan"),
    (re.compile(r"\b(amiodarone|pacerone|cordarone)\b", re.I), "amiodarone"),
    (re.compile(r"\b(digoxin|lanoxin)\b", re.I), "digoxin"),
    (re.compile(r"\b(nitroglycerin)\b", re.I), "nitroglycerin"),
    (re.compile(r"\b(albuterol|proair|ventolin)\b", re.I), "albuterol"),
    (re.compile(r"\b(ipratropium|atrovent)\b", re.I), "ipratropium"),
    (re.compile(r"\b(gabapentin|neurontin)\b", re.I), "gabapentin"),
    (re.compile(r"\b(pregabalin|lyrica)\b", re.I), "pregabalin"),
    (re.compile(r"\b(levetiracetam|keppra)\b", re.I), "levetiracetam"),
    (re.compile(r"\b(phenytoin|dilantin|fosphenytoin)\b", re.I), "phenytoin"),
    (re.compile(r"\b(valproate|valproic|divalproex|depakote)\b", re.I), "valproate"),
    (re.compile(r"\b(tacrolimus|prograf)\b", re.I), "tacrolimus"),
    (re.compile(r"\b(mycophenolate|cellcept|myfortic)\b", re.I), "mycophenolate"),
    (re.compile(r"\b(levothyroxine|synthroid)\b", re.I), "levothyroxine"),
    (re.compile(r"\b(metformin|glucophage)\b", re.I), "metformin"),
    (re.compile(r"\b(albumin)\b", re.I), "albumin"),
    (re.compile(r"\b(thiamine)\b", re.I), "thiamine"),
    (re.compile(r"\b(folic acid)\b", re.I), "folic_acid"),
    (re.compile(r"\b(ascorbic acid|vitamin c)\b", re.I), "ascorbic_acid"),
    (re.compile(r"\b(phytonadione|vitamin k)\b", re.I), "phytonadione"),
    (re.compile(r"\b(diphenhydramine|benadryl)\b", re.I), "diphenhydramine"),
    (re.compile(r"\b(ketorolac|toradol)\b", re.I), "ketorolac"),
    (re.compile(r"\b(ibuprofen|motrin|advil)\b", re.I), "ibuprofen"),
    (re.compile(r"\b(lidocaine)\b", re.I), "lidocaine"),
    (re.compile(r"\b(melatonin)\b", re.I), "melatonin"),
    (re.compile(r"\b(trazodone)\b", re.I), "trazodone"),
    (re.compile(r"\b(spironolactone|aldactone)\b", re.I), "spironolactone"),
    (re.compile(r"\b(hydrochlorothiazide|hctz)\b", re.I), "hydrochlorothiazide"),
    (re.compile(r"\b(torsemide)\b", re.I), "torsemide"),
    (re.compile(r"\b(bumetanide|bumex)\b", re.I), "bumetanide"),
    (re.compile(r"\b(acetazolamide|diamox)\b", re.I), "acetazolamide"),
    (re.compile(r"\b(tranexamic acid)\b", re.I), "tranexamic_acid"),
    (re.compile(r"\b(rocuronium|cisatracurium|vecuronium|succinylcholine)\b", re.I), "neuromuscular_blocker"),
    (re.compile(r"\b(naloxone|narcan)\b", re.I), "naloxone"),
    (re.compile(r"\b(glucagon)\b", re.I), "glucagon"),
    (re.compile(r"\b(allopurinol)\b", re.I), "allopurinol"),
    (re.compile(r"\b(colchicine)\b", re.I), "colchicine"),
    (re.compile(r"\b(tamsulosin|flomax)\b", re.I), "tamsulosin"),
    (re.compile(r"\b(finasteride)\b", re.I), "finasteride"),
    (re.compile(r"\b(sertraline|zoloft)\b", re.I), "sertraline"),
    (re.compile(r"\b(citalopram|escitalopram|lexapro)\b", re.I), "citalopram_escitalopram"),
    (re.compile(r"\b(duloxetine|cymbalta)\b", re.I), "duloxetine"),
    (re.compile(r"\b(mirtazapine|remeron)\b", re.I), "mirtazapine"),
    (re.compile(r"\b(clonidine)\b", re.I), "clonidine"),
    (re.compile(r"\b(midodrine)\b", re.I), "midodrine"),
    (re.compile(r"\b(octreotide|sandostatin)\b", re.I), "octreotide"),
    (re.compile(r"\b(rifaximin|xifaxan)\b", re.I), "rifaximin"),
    (re.compile(r"\b(sucralfate|carafate)\b", re.I), "sucralfate"),
    (re.compile(r"\b(sodium chloride\s*3%|hypertonic saline)\b", re.I), "hypertonic_saline_3pct"),
]

# Fallback automatic generic-name stripper for 100% full-formulary coverage!
STRIP_TAIL_PAT = re.compile(
    r"\b(sodium|potassium|calcium|magnesium|hcl|hydrochloride|sulfate|sulphate|maleate|tartrate|"
    r"succinate|mesylate|acetate|besylate|fumarate|citrate|phosphate|gluconate|chloride|bromide|"
    r"nitrate|lactate|carbonate|bicarbonate|hydrate|monohydrate|dihydrate|trihydrate|anhydrous|"
    r"pamoate|valerate|propionate|dipropionate|furoate|acetonide|benzoate|stearate|oleate|"
    r"iv|po|sc|sq|im|pr|sl|ng|og|ivpb|ivp|oral|intravenous|subcutaneous|injection|inj|soln|solution|"
    r"tab|tablet|tablets|cap|capsule|capsules|susp|suspension|syrup|elixir|powder|packet|pkt|"
    r"chewable|chew|er|xr|sr|dr|cr|xl|la|sa|ec|odt|pf|ud|hfa|mdi|neb|nebulizer|inhaler|inhalation|"
    r"patch|film|suppository|supp|concentrate|conc|drip|bolus|bag|vial|amp|ampule|premix|"
    r"mg|mcg|ug|gm|g|ml|l|meq|mmol|unit|units|u|iu|%|hr|hrs|hour|hours)\b.*$",
    re.I,
)

IV_ROUTE_PAT = re.compile(r"(^iv$|\biv\b|iv drip|ivpb|ivp|intravenous)", re.I)
SUBQ_ROUTE_PAT = re.compile(r"(\bsc\b|\bsq\b|subq|subcut)", re.I)
ORAL_ROUTE_PAT = re.compile(r"(\bpo\b|oral|\bng\b|\bog\b|enteral|tube|gtube|jtube)", re.I)
KCL_PREMIX_PAT = re.compile(r"(dextrose|sodium chloride|\bns\b|1/2\s*ns|0\.45%|0\.9%|lactated|ringer|\bd5)", re.I)


def classify_drug_full_formulary(raw_name: str | None, route: str | None = None, source: str = "") -> str | None:
    """
    100% Full-Formulary canonical classifier with explicit route separation for route-critical drugs.
    Returns canonical drug key or None ONLY for non-drug carriers/flushes/supplies/local non-systemic products.
    """
    if not raw_name or not isinstance(raw_name, str):
        return None
    s = raw_name.strip()
    if not s or len(s) < 2:
        return None

    # Allow hypertonic saline 3% BEFORE generic carrier filter!
    if re.search(r"sodium chloride\s*3%|hypertonic saline|3%\s*nacl", s, re.I):
        return "hypertonic_saline_3pct"

    if NON_DRUG_OR_CARRIER_PAT.search(s):
        return None
    if LOCAL_NON_SYSTEMIC_PAT.search(s):
        return None
    if re.search(r"\bpatch\b", s, re.I) and not SYSTEMIC_PATCH_ALLOW.search(s):
        return None

    r_str = (route or "").strip() if isinstance(route, str) else ""

    # --- Route-critical drug 1: Heparin (explicit IV therapeutic vs SubQ prophylactic vs Ambiguous!) ---
    if re.search(r"\bheparin\b", s, re.I) and not re.search(r"enoxaparin|dalteparin|fondaparinux|lovenox", s, re.I):
        if re.search(r"flush|lock|dwell|cath|dialysis|hemodialysis|impella|iabp|citrate|\b10\s*unit|\b100\s*unit", s, re.I):
            return None
        if re.search(r"prophylaxis|subq|subcut|\b5000\s*unit|\b5,000\s*unit|\b7500\s*unit", s, re.I) or SUBQ_ROUTE_PAT.search(r_str):
            if not re.search(r"25000|25,000|iv\s*drip", s, re.I):
                return "heparin_subq_prophylactic"
        if re.search(r"25000|25,000|1000\s*unit/500|2000\s*unit/1,000|bolus\s+from\s+bag|anti-xa|iv\s*drip", s, re.I) or IV_ROUTE_PAT.search(r_str) or source == "icu_inputevents":
            return "heparin_iv_therapeutic"
        if re.search(r"injection", r_str, re.I):
            return "heparin_route_ambiguous_injection"
        return "heparin_route_unresolved"

    # --- Route-critical drug 2: Vancomycin (IV vs Oral strictly separated!) ---
    if re.search(r"\bvancomycin\b", s, re.I):
        if re.search(r"\b(oral|capsule|solution.*po|enema)\b", s, re.I) or ORAL_ROUTE_PAT.search(r_str):
            return "vancomycin_oral"
        if IV_ROUTE_PAT.search(r_str) or source in ("icu_inputevents", "ed_pyxis") or re.search(r"\b(iv|vial|bag|premix|infusion)\b", s, re.I):
            return "vancomycin_iv"
        # Default remaining inpatient hospital vancomycin (when route null on eMAR without oral keyword)
        return "vancomycin_iv"

    # --- Route-critical drug 3: Potassium Chloride (replacement vs IV maintenance premix separated!) ---
    if re.search(r"\b(potassium chloride|kcl|k-dur|klor-con|micro-k)\b", s, re.I):
        if KCL_PREMIX_PAT.search(s):
            return "kcl_maintenance_fluid_premix"
        return "potassium_chloride_replacement"

    # --- Fixed multi-ingredient combinations ---
    for pat, cname in COMBO_RULES:
        if pat.search(s):
            return cname

    # --- Curated single-ingredient canonical names ---
    for pat, cname in CURATED_ALIASES:
        if pat.search(s):
            return cname

    # --- 100% Full-Formulary automatic base-name fallback! ---
    cleaned = re.sub(r"\([^)]*\)|\[[^\]]*\]", " ", s.lower())
    cleaned = re.sub(r"\d+(\.\d+)?\s*(%|mg|mcg|ug|g|gm|ml|l|meq|mmol|unit|units|u|iu)?(/[\w.]+)?", " ", cleaned)
    cleaned = re.sub(r"[^a-z\s-]", " ", cleaned)
    cleaned = STRIP_TAIL_PAT.sub("", cleaned).strip(" -")
    tokens = [t for t in re.split(r"[\s-]+", cleaned) if len(t) >= 3]
    if not tokens:
        return None
    # Keep first 1-2 meaningful ingredient tokens
    key = "_".join(tokens[:2]) if len(tokens) >= 2 and tokens[0] in ("sodium", "potassium", "calcium", "magnesium", "ferrous", "zinc", "vitamin", "methyl", "alpha", "beta", "human") else tokens[0]
    if key in ("normal", "sterile", "dextrose", "water", "saline", "plain", "custom", "study", "investigational", "placebo", "blank", "none", "unknown", "other", "misc", "flush", "device", "supply"):
        return None
    return key


def wilson_ci_pct(k: int, n: int) -> tuple[float, float]:
    if n <= 0:
        return np.nan, np.nan
    z = 1.959963984540054
    p = k / n
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / den
    rad = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / den
    return round(100.0 * max(0.0, ctr - rad), 2), round(100.0 * min(1.0, ctr + rad), 2)


def main():
    t0 = time.time()
    conn = psycopg2.connect(host="localhost", port=5432, dbname="mimiciv", user="postgres")
    cur = conn.cursor()

    print("[1/5] Building TRUE admission-level 2017-2022 MIMIC-IV cohort...", flush=True)
    cur.execute("""
        DROP TABLE IF EXISTS pg_temp.tmp_ff_coh;
        CREATE TEMP TABLE tmp_ff_coh AS
        SELECT
            a.hadm_id, a.subject_id, a.admittime, a.dischtime,
            EXTRACT(EPOCH FROM (a.dischtime - a.admittime))/3600.0 AS los_hrs,
            p.anchor_age + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year) AS age_at_adm
        FROM mimiciv_hosp.admissions a
        JOIN mimiciv_hosp.patients p ON a.subject_id = p.subject_id
        WHERE EXTRACT(EPOCH FROM (a.dischtime - a.admittime))/3600.0 >= 24.0
          AND (p.anchor_age + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) >= 18
          AND (CAST(SPLIT_PART(p.anchor_year_group, ' - ', 1) AS int) + (EXTRACT(YEAR FROM a.admittime)::int - p.anchor_year)) >= 2017;
        CREATE UNIQUE INDEX idx_tmp_ff_hadm ON pg_temp.tmp_ff_coh(hadm_id);
        ANALYZE pg_temp.tmp_ff_coh;
    """)
    conn.commit()
    coh_map = dict(pd.read_sql("SELECT hadm_id, subject_id FROM pg_temp.tmp_ff_coh", conn).values)
    print(f"  MIMIC-IV 2017-2022 cohort: {len(coh_map):,} adms, {len(set(coh_map.values())):,} unique patients", flush=True)

    # Pull ALL in-window [-6, 24h) medication rows from ALL 6 MIMIC-IV tables (zero drug pre-filtering!)
    print("[2/5] Extracting 100% of in-window [-6h, +24h) medication rows across all 6 MIMIC-IV sources...", flush=True)
    rx = pd.read_sql("""
        SELECT r.hadm_id, r.drug, r.route, r.poe_id, r.pharmacy_id,
               CASE WHEN p.ordertime >= c.admittime - INTERVAL '6 hours'
                     AND p.ordertime <  c.admittime + INTERVAL '24 hours' THEN 1 ELSE 0 END AS poe_in_win
        FROM mimiciv_hosp.prescriptions r
        JOIN pg_temp.tmp_ff_coh c ON r.hadm_id = c.hadm_id
        LEFT JOIN mimiciv_hosp.poe p ON r.poe_id = p.poe_id
        WHERE r.drug_type = 'MAIN'
          AND r.starttime >= c.admittime - INTERVAL '6 hours'
          AND r.starttime <  c.admittime + INTERVAL '24 hours';
    """, conn)
    rx["ing"] = [classify_drug_full_formulary(d, rt, "rx") for d, rt in zip(rx["drug"], rx["route"])]
    rx_cov = 100.0 * rx["ing"].notna().mean()
    print(f"  Prescriptions MAIN: {len(rx):,} total rows -> {rx['ing'].notna().sum():,} mapped systemic ({rx_cov:.1f}%, {time.time()-t0:.1f}s)", flush=True)

    # Build in-window pharmacy route lookup (NO +48h leakage — strictly <= 24h!)
    ph = pd.read_sql("""
        SELECT ph.hadm_id, ph.medication, ph.route, ph.pharmacy_id, ph.poe_id
        FROM mimiciv_hosp.pharmacy ph
        JOIN pg_temp.tmp_ff_coh c ON ph.hadm_id = c.hadm_id
        WHERE ph.entertime >= c.admittime - INTERVAL '6 hours'
          AND ph.entertime <  c.admittime + INTERVAL '24 hours';
    """, conn)
    ph["ing"] = [classify_drug_full_formulary(d, rt, "pharmacy") for d, rt in zip(ph["medication"], ph["route"])]
    print(f"  Pharmacy entertime: {len(ph):,} total rows -> {ph['ing'].notna().sum():,} mapped ({time.time()-t0:.1f}s)", flush=True)

    # eMAR joined to poe_detail Route & pharmacy route (strictly same order key, NO future +48h!)
    em = pd.read_sql("""
        SELECT e.hadm_id, e.medication, e.event_txt,
               COALESCE(pd.field_value, ph.route) AS resolved_route,
               CASE WHEN p.ordertime >= c.admittime - INTERVAL '6 hours'
                     AND p.ordertime <  c.admittime + INTERVAL '24 hours' THEN 1 ELSE 0 END AS poe_in_win
        FROM mimiciv_hosp.emar e
        JOIN pg_temp.tmp_ff_coh c ON e.hadm_id = c.hadm_id
        LEFT JOIN mimiciv_hosp.poe p ON e.poe_id = p.poe_id
        LEFT JOIN mimiciv_hosp.poe_detail pd ON e.poe_id = pd.poe_id AND pd.field_name = 'Route'
        LEFT JOIN mimiciv_hosp.pharmacy ph ON e.pharmacy_id = ph.pharmacy_id
        WHERE e.charttime >= c.admittime - INTERVAL '6 hours'
          AND e.charttime <  c.admittime + INTERVAL '24 hours';
    """, conn)
    em["ing"] = [classify_drug_full_formulary(d, rt, "emar") for d, rt in zip(em["medication"], em["resolved_route"])]
    em["is_given"] = em["event_txt"].isin(MIMIC_GIVEN_EVENTS)
    em["is_exp_ng"] = em["event_txt"].isin(MIMIC_EXPLICIT_NG)
    print(f"  eMAR (+poe_detail route): {len(em):,} total rows -> {em['ing'].notna().sum():,} mapped ({time.time()-t0:.1f}s)", flush=True)

    inp = pd.read_sql("""
        SELECT i.hadm_id, d.label AS drug
        FROM mimiciv_icu.inputevents i
        JOIN pg_temp.tmp_ff_coh c ON i.hadm_id = c.hadm_id
        JOIN mimiciv_icu.d_items d ON i.itemid = d.itemid
        WHERE i.starttime >= c.admittime - INTERVAL '6 hours'
          AND i.starttime <  c.admittime + INTERVAL '24 hours'
          AND COALESCE(i.amount, 0) > 0
          AND i.statusdescription <> 'Rewritten';
    """, conn)
    inp["ing"] = [classify_drug_full_formulary(d, "IV", "icu_inputevents") for d in inp["drug"]]
    print(f"  ICU inputevents: {len(inp):,} total rows -> {inp['ing'].notna().sum():,} mapped ({time.time()-t0:.1f}s)", flush=True)

    pyx = pd.read_sql("""
        SELECT ed.hadm_id, px.name AS drug
        FROM mimiciv_ed.pyxis px
        JOIN mimiciv_ed.edstays ed ON px.stay_id = ed.stay_id
        JOIN pg_temp.tmp_ff_coh c ON ed.hadm_id = c.hadm_id
        WHERE px.charttime >= c.admittime - INTERVAL '6 hours'
          AND px.charttime <  c.admittime + INTERVAL '24 hours';
    """, conn)
    pyx["ing"] = [classify_drug_full_formulary(d, None, "ed_pyxis") for d in pyx["drug"]]
    print(f"  ED Pyxis strictly [-6,24h): {len(pyx):,} total rows -> {pyx['ing'].notna().sum():,} mapped ({time.time()-t0:.1f}s)", flush=True)
    conn.close()

    # Build per-ingredient admission sets for ALL 6 raw switches!
    print("\n[3/5] Computing ALL 6 raw switches + 5 mutually exclusive clinical states for 100% of MIMIC-IV formulary...", flush=True)
    def build_ing_dict(df_sub):
        d = defaultdict(set)
        for h, ing in zip(df_sub["hadm_id"], df_sub["ing"]):
            if ing is not None:
                d[ing].add(int(h))
        return d

    d_rx = build_ing_dict(rx.dropna(subset=["ing"]))
    d_rx_poe = build_ing_dict(rx.loc[(rx["ing"].notna()) & (rx["poe_in_win"] == 1)])
    d_ph = build_ing_dict(ph.dropna(subset=["ing"]))
    d_em_g = build_ing_dict(em.loc[(em["ing"].notna()) & (em["is_given"])])
    d_em_ng = build_ing_dict(em.loc[(em["ing"].notna()) & (em["is_exp_ng"])])
    d_em_poe = build_ing_dict(em.loc[(em["ing"].notna()) & (em["poe_in_win"] == 1)])
    d_inp = build_ing_dict(inp.dropna(subset=["ing"]))
    d_pyx = build_ing_dict(pyx.dropna(subset=["ing"]))

    all_m_ings = sorted(set(d_rx) | set(d_ph) | set(d_em_g) | set(d_inp) | set(d_pyx))
    print(f"  Total distinct canonical systemic drugs discovered in MIMIC-IV 2017-2022: {len(all_m_ings):,}", flush=True)

    m_rows = []
    for ing in all_m_ings:
        R = d_rx[ing]
        POE = d_rx_poe[ing] | d_em_poe[ing]
        PH = d_ph[ing]
        ORD = POE | PH
        EG = d_em_g[ing]
        ENG = d_em_ng[ing]
        INP = d_inp[ing]
        ADM = EG | INP
        PYX = d_pyx[ing]
        ANY_ALL = ORD | R | ADM | PYX
        if not ANY_ALL:
            continue

        # 5 Mutually Exclusive Human-Friendly Clinical Provenance States (summing to 100% of ANY_ALL!)
        st1_closed = R & ADM
        st2_rx_ng = R - ADM
        st2a_exp_ng = st2_rx_ng & ENG
        st2b_no_scan = st2_rx_ng - ENG
        st3_poe_adm_norx = (ADM - R) & ORD
        st4_direct_adm_noord = (ADM - R) - ORD
        rem = ANY_ALL - st1_closed - st2_rx_ng - st3_poe_adm_norx - st4_direct_adm_noord
        st5a_pyxis_only = rem & PYX
        st5b_order_canceled = rem - PYX

        assert len(st1_closed) + len(st2_rx_ng) + len(st3_poe_adm_norx) + len(st4_direct_adm_noord) + len(st5a_pyxis_only) + len(st5b_order_canceled) == len(ANY_ALL)

        # Unique patient counts (for exact binomial precision floors!)
        n_pat_any = len({coh_map[h] for h in ANY_ALL})
        n_pat_rx = len({coh_map[h] for h in R})
        n_pat_adm = len({coh_map[h] for h in ADM})
        min_pat_den = min(n_pat_rx, n_pat_adm)

        n_rx, n_adm = len(R), len(ADM)
        rx_ng_k = len(st2_rx_ng)
        adm_norx_k = len(ADM - R)
        emar_miss_icu_k = len(INP - EG)
        rng_lo, rng_hi = wilson_ci_pct(rx_ng_k, n_rx)
        anr_lo, anr_hi = wilson_ci_pct(adm_norx_k, n_adm)

        m_rows.append({
            "drug": ing,
            "n_adm_any": len(ANY_ALL),
            "n_pat_any": n_pat_any,
            "n_pat_rx": n_pat_rx,
            "n_pat_admin": n_pat_adm,
            "min_pat_den": min_pat_den,
            "meets_385_5pct": int(min_pat_den >= 385),
            "meets_1068_3pct": int(min_pat_den >= 1068),
            # 6 raw switch totals
            "raw_poe": len(POE),
            "raw_pharmacy": len(PH),
            "raw_rx": n_rx,
            "raw_emar_given": len(EG),
            "raw_emar_explicit_ng": len(ENG),
            "raw_icu_inp": len(INP),
            "raw_pyxis": len(PYX),
            # 5 mutually exclusive clinical provenance states (100% partition of ANY_ALL!)
            "st1_closed_loop": len(st1_closed),
            "st2a_rx_explicit_not_given": len(st2a_exp_ng),
            "st2b_rx_not_given_no_scan": len(st2b_no_scan),
            "st3_poe_admin_rx_dropped": len(st3_poe_adm_norx),
            "st4_direct_admin_no_order": len(st4_direct_adm_noord),
            "st5a_pyxis_dispensed_only": len(st5a_pyxis_only),
            "st5b_order_canceled_only": len(st5b_order_canceled),
            # Headline error rates + Wilson 95% CIs
            "rx_not_given_pct": round(100.0 * rx_ng_k / n_rx, 2) if n_rx else np.nan,
            "rx_ng_ci_lo": rng_lo,
            "rx_ng_ci_hi": rng_hi,
            "rx_ng_explicit_share_pct": round(100.0 * len(st2a_exp_ng) / rx_ng_k, 1) if rx_ng_k else np.nan,
            "admin_missing_rx_pct": round(100.0 * adm_norx_k / n_adm, 2) if n_adm else np.nan,
            "adm_norx_ci_lo": anr_lo,
            "adm_norx_ci_hi": anr_hi,
            "missing_rx_has_order_pct": round(100.0 * len(st3_poe_adm_norx) / adm_norx_k, 1) if adm_norx_k else np.nan,
            "emar_missed_icu_pct": round(100.0 * emar_miss_icu_k / n_adm, 2) if n_adm else np.nan,
        })

    df_m = pd.DataFrame(m_rows).sort_values("n_adm_any", ascending=False).reset_index(drop=True)
    df_m.to_csv(OUT / "mimic4_full_formulary_all.csv", index=False)

    # --------------------------------------------------------------------------
    # 4. Full-Formulary scan of RAW NWICU v0.1.0 (N=56,542 adms, 25,177 unique patients)
    # --------------------------------------------------------------------------
    print(f"\n[4/5] Scanning 100% of RAW NWICU v0.1.0 formulary ({time.time()-t0:.1f}s)...", flush=True)
    nw_adm = pd.read_csv(NW_DIR / "nw_hosp/admissions.csv.gz", usecols=["subject_id", "hadm_id", "admittime", "dischtime"])
    nw_pat = pd.read_csv(NW_DIR / "nw_hosp/patients.csv.gz", usecols=["subject_id", "anchor_age"])
    nw_coh = nw_adm.merge(nw_pat, on="subject_id", how="inner")
    nw_coh["admittime"] = pd.to_datetime(nw_coh["admittime"])
    nw_coh["dischtime"] = pd.to_datetime(nw_coh["dischtime"])
    nw_coh["los_hrs"] = (nw_coh["dischtime"] - nw_coh["admittime"]).dt.total_seconds() / 3600.0
    nw_coh = nw_coh[(nw_coh["los_hrs"] >= 24.0) & (nw_coh["anchor_age"] >= 18)].copy()
    nw_adm_map = dict(zip(nw_coh["hadm_id"], nw_coh["admittime"]))
    nw_subj_map = dict(zip(nw_coh["hadm_id"], nw_coh["subject_id"]))
    nw_hset = set(nw_coh["hadm_id"])

    nw_rx = pd.read_csv(NW_DIR / "nw_hosp/prescriptions.csv.gz", usecols=["hadm_id", "pharmacy_id", "starttime", "drug", "route"])
    nw_rx = nw_rx[nw_rx["hadm_id"].isin(nw_hset)].copy()
    nw_rx["hrs"] = (pd.to_datetime(nw_rx["starttime"]) - nw_rx["hadm_id"].map(nw_adm_map)).dt.total_seconds() / 3600.0
    # Strictly <= 24h route lookup via (hadm_id, pharmacy_id) (zero future leakage!)
    nw_rx_w = nw_rx[(nw_rx["hrs"] >= -6.0) & (nw_rx["hrs"] < 24.0)].copy()
    nw_route_map = dict(
        zip(
            zip(nw_rx_w["hadm_id"], nw_rx_w["pharmacy_id"]),
            nw_rx_w["route"].fillna(""),
        )
    )
    nw_rx_w["ing"] = [classify_drug_full_formulary(d, rt, "nw_rx") for d, rt in zip(nw_rx_w["drug"], nw_rx_w["route"])]
    d_nwrx = build_ing_dict(nw_rx_w.dropna(subset=["ing"]))

    d_nw_eg = defaultdict(set)
    d_nw_eng = defaultdict(set)
    for ch in pd.read_csv(NW_DIR / "nw_hosp/emar.csv.gz", usecols=["hadm_id", "pharmacy_id", "charttime", "medication", "event_txt"], chunksize=1_500_000):
        ch = ch[ch["hadm_id"].isin(nw_hset)]
        if len(ch) == 0:
            continue
        hrs = (pd.to_datetime(ch["charttime"]) - ch["hadm_id"].map(nw_adm_map)).dt.total_seconds() / 3600.0
        ch = ch[(hrs >= -6.0) & (hrs < 24.0)].copy()
        if len(ch) == 0:
            continue
        rts = [nw_route_map.get((h, p), "") for h, p in zip(ch["hadm_id"], ch["pharmacy_id"])]
        ings = [classify_drug_full_formulary(d, rt, "nw_emar") for d, rt in zip(ch["medication"], rts)]
        for h, ing, ev in zip(ch["hadm_id"], ings, ch["event_txt"]):
            if ing is None:
                continue
            if ev in ("Confirmed", "Applied"):
                d_nw_eg[ing].add(int(h))
            elif ev == "Not Given":
                d_nw_eng[ing].add(int(h))

    all_nw_ings = sorted(set(d_nwrx) | set(d_nw_eg) | set(d_nw_eng))
    print(f"  Total distinct canonical systemic drugs discovered in NWICU: {len(all_nw_ings):,} ({time.time()-t0:.1f}s)", flush=True)

    nw_rows = []
    for ing in all_nw_ings:
        R, EG, ENG = d_nwrx[ing], d_nw_eg[ing], d_nw_eng[ing]
        U = R | EG
        if not U:
            continue
        n_pat_any = len({nw_subj_map[h] for h in U})
        n_pat_rx = len({nw_subj_map[h] for h in R})
        n_pat_adm = len({nw_subj_map[h] for h in EG})
        min_pat = min(n_pat_rx, n_pat_adm)
        rx_ng_k = len(R - EG)
        adm_norx_k = len(EG - R)
        rlo, rhi = wilson_ci_pct(rx_ng_k, len(R))
        nw_rows.append({
            "drug": ing,
            "nw_n_adm_any": len(U),
            "nw_n_pat_any": n_pat_any,
            "nw_n_pat_rx": n_pat_rx,
            "nw_n_pat_admin": n_pat_adm,
            "nw_min_pat_den": min_pat,
            "nw_meets_385_5pct": int(min_pat >= 385),
            "nw_meets_1068_3pct": int(min_pat >= 1068),
            "nw_st1_closed_loop": len(R & EG),
            "nw_st2_rx_not_given": rx_ng_k,
            "nw_st2_explicit_ng": len((R - EG) & ENG),
            "nw_st34_admin_outside_rx_win": adm_norx_k,
            "nw_rx_not_given_pct": round(100.0 * rx_ng_k / len(R), 2) if len(R) else np.nan,
            "nw_rx_ng_ci_lo": rlo,
            "nw_rx_ng_ci_hi": rhi,
            "nw_admin_outside_rx_pct": round(100.0 * adm_norx_k / len(EG), 2) if len(EG) else np.nan,
        })
    df_nw = pd.DataFrame(nw_rows).sort_values("nw_n_adm_any", ascending=False).reset_index(drop=True)
    df_nw.to_csv(OUT / "nwicu_full_formulary_all.csv", index=False)

    # --------------------------------------------------------------------------
    # 5. Merge + Objective Clustering at BOTH n>=1,068 (+/-3%) and n>=385 (+/-5%)
    # --------------------------------------------------------------------------
    merged = df_m.merge(df_nw, on="drug", how="outer")
    merged.to_csv(OUT / "dual_db_full_formulary_merged.csv", index=False)

    print("\n=== FULL-FORMULARY PRECISION FLOOR SUMMARY ===", flush=True)
    m_385 = df_m[df_m["meets_385_5pct"] == 1].copy()
    m_1068 = df_m[df_m["meets_1068_3pct"] == 1].copy()
    nw_385 = df_nw[df_nw["nw_meets_385_5pct"] == 1].copy()
    nw_1068 = df_nw[df_nw["nw_meets_1068_3pct"] == 1].copy()
    both_385 = merged[(merged["meets_385_5pct"] == 1) & (merged["nw_meets_385_5pct"] == 1)].copy()
    both_1068 = merged[(merged["meets_1068_3pct"] == 1) & (merged["nw_meets_1068_3pct"] == 1)].copy()

    summary = {
        "mimic_total_systemic_drugs_N_ge_1": int(len(df_m)),
        "mimic_drugs_pat_ge_385_5pct": int(len(m_385)),
        "mimic_drugs_pat_ge_1068_3pct": int(len(m_1068)),
        "nwicu_total_systemic_drugs_N_ge_1": int(len(df_nw)),
        "nwicu_drugs_pat_ge_385_5pct": int(len(nw_385)),
        "nwicu_drugs_pat_ge_1068_3pct": int(len(nw_1068)),
        "shared_both_dbs_ge_385": int(len(both_385)),
        "shared_both_dbs_ge_1068": int(len(both_1068)),
    }
    print(json.dumps(summary, indent=2), flush=True)
    (OUT / "formulary_precision_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Run objective K-Means (k=2..6 silhouette) on MIMIC-IV at BOTH >=1,068 and >=385!
    for tag, sub_df in [("MIMIC_pat_ge_1068_3pct", m_1068), ("MIMIC_pat_ge_385_5pct", m_385)]:
        X = StandardScaler().fit_transform(sub_df[["rx_not_given_pct", "admin_missing_rx_pct", "emar_missed_icu_pct"]].to_numpy())
        sils = {}
        for k in range(2, 7):
            km = KMeans(n_clusters=k, n_init=50, random_state=42).fit(X)
            sils[k] = round(float(silhouette_score(X, km.labels_)), 4)
        km4 = KMeans(n_clusters=4, n_init=50, random_state=42).fit(X)
        sub_df = sub_df.copy()
        sub_df["cluster_k4"] = km4.labels_
        print(f"\n--- Objective Clustering ({tag}, N_drugs={len(sub_df)}): silhouettes={sils} ---")
        cl_sum = sub_df.groupby("cluster_k4").agg(
            n_drugs=("drug", "count"),
            mean_rx_ng=("rx_not_given_pct", "mean"),
            mean_adm_norx=("admin_missing_rx_pct", "mean"),
            mean_icu_miss=("emar_missed_icu_pct", "mean"),
            top_examples=("drug", lambda s: ", ".join(s.head(6).tolist())),
        ).round(1)
        print(cl_sum.to_string(), flush=True)
        sub_df.to_csv(OUT / f"{tag}_clustered.csv", index=False)

    # Print clean Top-50 shared/major drugs (sorted by MIMIC unique patients) so user & I can inspect together!
    print("\n=== TOP 50 DRUGS MEETING >=1,068 UNIQUE PATIENTS IN MIMIC-IV (WITH NWICU SIDE-BY-SIDE) ===", flush=True)
    top_show = merged[merged["meets_1068_3pct"] == 1].sort_values("n_pat_any", ascending=False).head(55)
    cols = [
        "drug", "n_pat_any", "rx_not_given_pct", "admin_missing_rx_pct",
        "missing_rx_has_order_pct", "emar_missed_icu_pct",
        "nw_n_pat_any", "nw_rx_not_given_pct", "nw_meets_385_5pct",
    ]
    print(top_show[cols].to_string(index=False), flush=True)
    print(f"\nFULL FORMULARY SCAN COMPLETE in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
