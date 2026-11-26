import os
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from config import PROCESSED, TABLES, SEED

BASELINE = ['age','ecog','treatment_arm','pdl1_percent','tmb_mut_per_mb','KRAS','STK11','KEAP1','TP53','ctdna_vaf_w0','il6_pg_ml_w0','ifng_pg_ml_w0']
MOLECULAR = [f'{name}_log2_change_w3' for name in ('ctdna_vaf','il6_pg_ml','ifng_pg_ml')]


def train_models():
    cohort = pd.read_csv(os.path.join(PROCESSED,'cohort.csv'))
    cohort = cohort.loc[(cohort.pfs_days>21)&cohort.response_w12.notna()].copy()
    train, test = train_test_split(cohort,test_size=.30,random_state=SEED,stratify=cohort.response_w12)
    predictions = test[['patient_id','response_w12']].copy(); metrics = []; coefficients = []
    for name, features in [('Baseline',BASELINE),('Baseline + molecular',BASELINE+MOLECULAR)]:
        numeric = [feature for feature in features if feature!='treatment_arm']
        transform = ColumnTransformer([('numeric',make_pipeline(SimpleImputer(strategy='median'),StandardScaler()),numeric),('arm',OneHotEncoder(drop='first',handle_unknown='ignore'),['treatment_arm'])])
        model = make_pipeline(transform,LogisticRegression(max_iter=1000))
        model.fit(train[features],train.response_w12)
        probability = model.predict_proba(test[features])[:,1]
        predictions[name] = probability
        metrics.append((name,len(train),len(test),roc_auc_score(test.response_w12,probability),average_precision_score(test.response_w12,probability),brier_score_loss(test.response_w12,probability)))
        coefficients.extend((name,feature,value) for feature,value in zip(transform.get_feature_names_out(),model[-1].coef_[0]))
    predictions.to_csv(os.path.join(TABLES,'heldout_predictions.csv'),index=False)
    pd.DataFrame(metrics,columns=['model','n_train','n_test','roc_auc','average_precision','brier']).to_csv(os.path.join(TABLES,'model_metrics.csv'),index=False)
    pd.DataFrame(coefficients,columns=['model','feature','coefficient']).to_csv(os.path.join(TABLES,'model_coefficients.csv'),index=False)

if __name__ == '__main__': train_models()
