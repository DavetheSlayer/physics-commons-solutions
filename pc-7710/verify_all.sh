#!/bin/bash
# Reproduce all rigorous checks for the PC-7710 package (single thread).
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
echo "== Kuang star / bond sanity =="; timeout 1800 python3 -c "
import sys; sys.path.insert(0,'.')
from cluster_ps import threshold
print('star W*',threshold(5,[(0,k,0.5) for k in range(1,5)]),'(Kuang 2.35581)')
print('bond W*',threshold(2,[(0,1,1.0)]),'(1+sqrt3=2.7320508)')"
echo "== A: 3x3 certificate at W=2.288 =="; python3 certify33.py 21/200 286/125 cert_check.json | tail -1
echo "== B: variational upper side at V=-2.16 =="; python3 verify_upper.py -2.16
