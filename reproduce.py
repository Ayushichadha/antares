"""Run the complete tensor experiment set offline in a disposable working tree."""
import os
from pathlib import Path
from shutil import copytree
from subprocess import run
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SCRIPTS = [
    'intro-example/check.py',
    'cut-boundary/check.py',
    'obstructions/check.py',
    'four-site/check.py',
    'search/pilot.py',
    'corpus/screen.py',
    'review/check.py',
]

def main():
    with TemporaryDirectory() as work:
        tmp = Path(work)
        copytree(ROOT / 'experiments', tmp / 'experiments')
        copytree(ROOT / 'data', tmp / 'data')
        for script in SCRIPTS:
            path = tmp / 'experiments' / script
            print(f'Checking {script}', flush=True)
            run([sys.executable, path.name], cwd=path.parent, check=True,
                env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1',
                     'PYTHONDONTWRITEBYTECODE':'1'})

if __name__ == '__main__':
    main()
