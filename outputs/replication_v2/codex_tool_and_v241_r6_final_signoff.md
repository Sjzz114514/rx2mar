# PASS — 16/16 P0s CLOSED (READY FOR v2.4 PACKAGING & MANUSCRIPT)

**G-Academician | Round 6 Focused Final Sign-Off | rx2mar v2.1.2**

| Release gate | Result |
|---|---|
| P0-04 / P1-05 | **CLOSED** |
| Cross-vendor insulin matching | **PASS** |
| Complete regression suite | **56/56 PASS** |
| Packaged-resource integrity | **3/3 PASS** |
| Historical protocol checksums | **12/12 PASS** |
| Certified scorecards | **2/2 PASS** |

## 1. P0-04 / P1-05 — CLOSED

Inspected `_INSULIN_CONC_SUFFIX_RE` and `_canonicalize_to_atlas_salt()` in [engine.py](./src/rx2mar/engine.py#L196). Concentration suffix removal now resolves recognized formulations before query matching.

The exact Round 5 counterexample now canonicalizes to `insulin_aspart` on both backends.

### Real-record replay

| Verification | MIMIC-IV | NWICU |
|---|---:|---:|
| NWICU aspart U-100 parent query | **1,369/1,369** | **1,369/1,369** |
| NWICU aspart formulation query | 1,369/1,369 | 1,369/1,369 |
| Hydrocortisone overlapping queries | 1,338/1,338 | 1,338/1,338 |
| Insulin lispro parent query | 5,283/5,283 | 5,283/5,283 |

The original NWICU sample was reproduced from the first 500,000 eMAR records using `Applied` administrations.

### Native MIMIC-IV confirmation

| Source | Round 5 | Round 6 |
|---|---:|---:|
| Prescriptions | 0/2 | **2/2** |
| Eligible eMAR administrations | 0/7 | **7/7** |
| Total | 0/9 | **9/9** |

Both parent and formulation queries passed independently.

### Symmetric formulation verification

| Formulation | MIMIC Rx | MIMIC eMAR | NWICU Rx | NWICU eMAR |
|---|---|---|---|---|
| `insulin_aspart` | PASS | PASS | PASS | PASS |
| `insulin_detemir` | PASS | PASS | PASS | PASS |
| `insulin_lispro` | PASS | PASS | PASS | PASS |
| `insulin_glargine` | PASS | PASS | PASS | PASS |
| `insulin_degludec` | PASS | PASS | PASS | PASS |
| `insulin_glulisine` | PASS | PASS | PASS | PASS |

**Negative control:** `INSULIN SYRINGE U-100` produced zero false matches.

All four requested regression controls passed across both channels and backends.

- `HYDROCORTISONE SOD SUCC (PF)`
- `DEXAMETHASONE SODIUM PHOSPHATE`
- `METHYLPREDNISOLONE SOD SUC(PF)`
- `D5 1/2NS`

The new [regression test](./tests/test_engine_api.py#L858) passed. Independent verification extended coverage to all six requested analogs.

## 2. Complete regression suite — PASS

```text
56 passed in 50.70s
```

All three requested test files executed using the specified Python interpreter and `PYTHONPATH`, with temporary CSV operations redirected to memory.

## 3. Resource and certified artifact integrity — PASS

| Resource | SHA-256 prefix | Byte-identical |
|---|---|---|
| Drug ontology | `ebca22455b685d35` | PASS |
| ATC dual-track | `d4ea545a79202c0a` | PASS |
| Formulary atlas | `1c34a9061867751e` | PASS |

All 12 registered historical protocol digests and both certified scorecard digests matched exactly.

The v2.3 addendum itself retains the previously documented limitation of lacking an independent historical checksum.

Verification used read-only PostgreSQL access and DataFrame replays with synthetic admission identifiers and timestamps. No files were modified.

## 4. Final decision

**PASS — 16/16 P0s CLOSED (READY FOR v2.4 PACKAGING & MANUSCRIPT)**

The sole Round 5 blocker is resolved. All requested Round 6 release gates passed. I authorize progression to v2.4 packaging and manuscript preparation.