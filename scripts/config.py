import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, 'data', 'raw')
PROCESSED = os.path.join(ROOT, 'data', 'processed')
FIGURES = os.path.join(ROOT, 'outputs', 'figures')
TABLES = os.path.join(ROOT, 'outputs', 'tables')
SEED = 42
N_PATIENTS = 360
for directory in (RAW, PROCESSED, FIGURES, TABLES): os.makedirs(directory, exist_ok=True)
