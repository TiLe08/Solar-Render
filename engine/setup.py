"""One command from a fresh checkout to a working toolkit. Uses only the standard library."""
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
PYTHON = ROOT/'.venv/bin/python'


def ready():
    return all(importlib.util.find_spec(n) for n in ('numpy', 'PIL', 'scipy'))


def enter():
    """Continue in the toolkit's own environment if this Python lacks the packages."""
    if not ready() and PYTHON.exists() and Path(sys.prefix) != ROOT/'.venv':
        os.execv(PYTHON, [str(PYTHON), *sys.argv])


def install():
    """Private environment with the pinned packages, then a compiled renderer."""
    if sys.version_info < (3, 12):
        raise ValueError(f'Python 3.12 or newer is needed, this is {sys.version.split()[0]}. Run setup with a newer one')
    if not shutil.which('g++'):
        raise ValueError('g++ is missing. On Debian or Ubuntu: apt-get install g++')
    if not ready():
        if not PYTHON.exists():
            print('Creating .venv', flush=True)
            subprocess.run([sys.executable, '-m', 'venv', str(ROOT/'.venv')], check=True)
        print('Installing NumPy, Pillow, SciPy and h5py', flush=True)
        subprocess.run([str(PYTHON), '-m', 'pip', 'install', '-q', '--disable-pip-version-check', '-r', str(ROOT/'requirements.txt'), 'scipy==1.17.0', 'h5py'], check=True)
    enter()
