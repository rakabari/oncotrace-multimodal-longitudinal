# OncoTrace
### Longitudinal molecular profiling and clinical response modeling in precision oncology

![Workflow](outputs/figures/workflow.png)

OncoTrace explores whether early circulating tumor DNA (ctDNA) and immune biomarker changes add predictive information to baseline clinical and genomic features in a simulated phase II non small cell lung cancer immunotherapy study.

## Scientific design

Two simulated treatment arms compare immunotherapy alone with immunotherapy plus chemotherapy. Clinical and genomic features are recorded at baseline. ctDNA variant allele fraction (VAF), IL-6 and IFN-γ are recorded at weeks 0, 3, 6 and 12; tumor measurements are recorded at weeks 0, 6 and 12. Progression events and random missed visits create incomplete followup. The simulation deliberately couples molecular changes, tumor changes and progression to a shared latent response variable.

The primary modeling task compares baseline predictors with baseline plus week 3 molecular changes for a week 12 response proxy. The response proxy is a 30% or greater reduction in simulated tumor diameter at week 12, with progression by week 12 classified as nonresponse. Missing imaging without prior progression is unevaluable. This is not a complete RECIST assessment or best overall response.

## Run locally

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python run.py
python -m unittest discover -s tests
```

Each script can also be run independently in order: `python scripts/simulate.py`, `python scripts/integrate.py`, `python scripts/summarize.py`, `python scripts/model.py`, `python scripts/visualize.py`. The fixed random seed is in `scripts/config.py`. All output files are regenerated on each full run.

## Results from the included synthetic dataset

| Held-out model | ROC AUC | Average precision | Brier score |
|---|---:|---:|---:|
| Baseline | 0.628 | 0.515 | 0.237 |
| Baseline + week 3 molecular changes | 0.840 | 0.795 | 0.156 |

The same stratified patient split (213 training, 92 test) is used for both logistic regression models. Imputation, scaling and encoding are fitted on training data only. The results demonstrate recovery of a signal deliberately encoded in the simulator, not evidence of clinical utility.

![Model evaluation](outputs/figures/model_evaluation.png)

### Molecular kinetics

![Molecular kinetics](outputs/figures/molecular_kinetics.png)

Median and interquartile ranges describe available samples grouped by the later response outcome. These are descriptive, not prospective predictions. Missingness and progression affect the observed sample composition.

### Landmark survival

![Landmark survival](outputs/figures/landmark_survival.png)

The Kaplan–Meier estimator uses patients still under observation and progression-free at day 21 with a measured week 3 ctDNA result. Time is measured from that landmark. Molecular response is at least 50% VAF reduction. Curves are unadjusted, without confidence intervals or hypothesis tests.

### Radiographic response

![Waterfall](outputs/figures/waterfall.png)

![Molecular versus radiographic response](outputs/figures/molecular_radiographic.png)

## Project layout

| Location | Contents |
|---|---|
| `scripts/` | Independent simulation, integration, summaries, modeling and visualization |
| `data/raw/` | Four source tables |
| `data/processed/` | Patient level analysis dataset |
| `outputs/figures/` | PNG and editable SVG figures |
| `outputs/tables/` | Cohort summary, missingness, heldout predictions, metrics and coefficients |
| `docs/` | Data dictionary and model documentation |
| `tests/` | Data integrity and temporal eligibility checks |
