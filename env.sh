# Source after changing to the repository root.
export PYTHONPATH=".:baseline:Software_in_the_Loop_Platform"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHON="${PYTHON:-.venv/bin/python}"
if [[ ! -x $PYTHON ]]; then echo 'Run ./setup.sh first' >&2;exit 1;fi
