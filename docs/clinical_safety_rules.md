# Real-world viability rules (defined BEFORE seeing docking results)

These rules are fixed up front so the safety audit cannot be bent to fit the scores. They apply to the
top docking candidates (Day 3). Each rejected high-scoring drug is documented with the rule it violated.

Context: dengue is typically an acute, self-limiting febrile illness in which a subset of patients develop
thrombocytopenia (low platelets), plasma leakage and raised liver enzymes. A repurposed antiviral therefore has to be
**short-course, preferably oral, and must not add bleeding or liver risk.**

| # | Rule | Action |
|---|------|--------|
| R1 | Increases bleeding risk (NSAIDs incl. aspirin, anticoagulants, antiplatelets, thrombolytics) | **Reject** |
| R2 | Known to cause thrombocytopenia or marrow suppression as a common effect (label) | **Reject** unless exposure is clearly short-course and benefit is argued |
| R3 | Boxed warning for hepatotoxicity, or frequent transaminase elevation | **Reject** |
| R4 | Cytotoxic / antineoplastic or IV-only therapy | **Reject** (not a plausible outpatient dengue drug) |
| R5 | Withdrawn from market, or boxed warning for fatal outcomes | **Reject** |
| R6 | Prodrug or topical-only formulation (no systemic exposure) | **Flag** |
| R7 | Strong QT prolongation, or heavy CYP3A4 interaction burden | **Flag** |
| R8 | Plasma exposure at the approved dose is far below the plausible target concentration (compare Cmax with the control IC50s) | **Flag** - state the gap explicitly |
| R9 | Pregnancy / paediatric contraindication | **Flag** (dengue affects children and pregnant women) |
| R10 | Already tested for dengue in a registered trial (ClinicalTrials.gov) | Record the outcome; present as context, not as a novel discovery |

Every statement about a drug's label, route or trial must carry a verified source (FDA/DailyMed label, PMID, NCT ID).

*This is a computational hypothesis-generation exercise. Nothing here is a treatment recommendation.*
