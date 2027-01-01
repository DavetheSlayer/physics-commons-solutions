#!/bin/bash
# Reproduce the rigorous checks of pc-7710-v2 (single thread).
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
echo "== A': 3x3 general-split certificate at W=4551/2000 =="
python3 certify33g.py 7768/100000,-4089/100000,162/100000,70892/100000,-6443/100000,8265/100000 4551/2000 cert_recheck.json | tail -1
echo "== B': 8x6 tile product at V0=-2.19 =="
python3 verify_tile.py tile_8x6_V-2.19.h5 -2.19
