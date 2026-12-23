"""rx2mar v2.1.4: Drop-In Inpatient EHR Medication Reconciliation & Bias QC Plugin."""
__version__ = "2.1.4"

# High-Level 3-Step User API + Offline Risk Screener
from .engine import (
    Rx2MarEngine,
    screen_drug_risk,
    connect_mimic4,
    connect_nwicu,
    reconcile_cohort,
    audit_exposure,
    clean_nwicu_drug_token,
)

# Low-Level Certified Core Primitives (Layers 1-5)
from .ontology import (
    DrugOntologyV2,
    DrugSpecV2,
    classify_clinical_role,
    resolve_route_category,
    resolve_route_dual_track,
    sanitize_lab_values,
    eval_censored_threshold,
    clean_formulary_token,
    is_hemolyzed_comment,
    select_as_of_route,
    verify_bundled_assets,
)
from .episodes import compute_active_order_flag, classify_five_states, build_five_extraction_paradigms, summarize_five_states
from .audit import exposure_confusion_metrics, clustered_proportion_ci, four_conditional_rates, differential_misclassification_test, ascertainment_diagnostics, classify_route_qc_tier, audit_timestamp_semantics
from .outcomes import compute_kdigo_creatinine_aki_decimal, aalen_johansen_cif, fit_scale_invariant_ow_rd_and_lor, paired_landmark_distortion, pd_triangulation_ancova
from .qba import BetaPrior, invert_2x2_exposure, probabilistic_qba_2x2, record_level_qba_logistic, conditional_pv_qba_v2, sesp_reparameterized_qba_v2, qba_tipping_point_grid
