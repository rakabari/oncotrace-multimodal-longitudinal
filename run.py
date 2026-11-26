import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
for script in ('simulate','integrate','summarize','model','visualize'):
    print(f'Running {script}',flush=True)
    subprocess.run([sys.executable,os.path.join(ROOT,'scripts',script+'.py')],check=True)
