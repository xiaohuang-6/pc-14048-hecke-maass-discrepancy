#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
cd "$(dirname "$0")"
exec python3 verify.py
