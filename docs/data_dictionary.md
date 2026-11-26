# Data dictionary

`patient_id` is the common key. Clinical and genomic tables contain one row per patient. Molecular and imaging tables contain one row per patient and scheduled week when observed.

| Table | Fields | Meaning / units |
|---|---|---|
| clinical | age, sex, smoking_history | years, simulated sex category, smoking category |
| clinical | ecog, treatment_arm | performance status 0–2, simulated randomized arm |
| clinical | pfs_days, pfs_event | observed follow-up in days, progression indicator (1 event, 0 censored) |
| clinical | adverse_event_grade, discontinuation | simulated grade 0–4, binary discontinuation flag |
| genomics | pdl1_percent, tmb_mut_per_mb | PD-L1 percent, mutations per megabase |
| genomics | KRAS, STK11, KEAP1, TP53 | simulated mutation presence (1/0) |
| molecular | week, ctdna_vaf | study week, VAF fraction (0–1) |
| molecular | il6_pg_ml, ifng_pg_ml | cytokine concentrations in pg/mL |
| imaging | week, tumor_mm | study week, simulated tumor diameter in mm |
| cohort | *_w0, *_w3, *_w6, *_w12 | measurements at indicated weeks |
| cohort | *_log2_change_w3 | log2 of week 3 / baseline measurement |
| cohort | tumor_change_w12 | percent change from baseline diameter |
| cohort | response_w12 | response proxy: ≥30% shrinkage without progression by day 84; missing if unevaluable |
| cohort | molecular_response_w3 | ≥50% VAF reduction; missing if unmeasured |
| cohort | ctdna_clearance_w3 | VAF below illustrative threshold 0.001; not validated assay clearance |

Blank values represent unavailable observations. Adverse events and discontinuation are descriptive variables and do not alter followup.
