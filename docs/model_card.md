# Model card

**Intended use:** demonstration of incremental biomarker prediction.

**Population:** patients with observed follow up beyond day 21 and evaluable week 12 response. Baseline and week 3 predictors only. Patients with missing week 3 predictors are retained with training set median imputation. No post landmark outcomes or safety features enter the model.

**Method:** L2 regularized logistic regression, fixed default regularization, patient level stratified 70/30 split. Numeric predictors are median imputed and standardized; treatment arm is one hot encoded. Models share identical training and test patients. ROC AUC, average precision and Brier score are reported on the heldout set.

**Limitations:** shared latent signal, selection by outcome availability, no repeated validation, no confidence intervals, no subgroup fairness audit, no external clinical validation. Calibration is visualized using five quantile bins.
