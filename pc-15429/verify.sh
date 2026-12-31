#!/bin/bash
# PC-15429 verification. Requires python3 with numpy, scipy.
# 1) Regenerate all tables and fits from the stored data (seconds):
#      ./verify.sh tables
# 2) Re-run a small independent reproduction from scratch (few minutes, ~200 MB):
#      ./verify.sh quick
set -e
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
case "$1" in
  tables)
    python3 make_tables.py
    python3 an_hole.py data/ed_L1[024]*.npz data/edW1_L1[024]*.npz
    ;;
  quick)
    mkdir -p quick
    python3 ed_run.py --L 8  --n 128 --seed 9001 --out quick/ed_L8.npz  >/dev/null
    python3 ed_run.py --L 10 --n 200 --seed 9002 --out quick/ed_L10.npz >/dev/null
    python3 ed_run.py --L 12 --n 100 --seed 9003 --out quick/ed_L12.npz >/dev/null
    python3 typ_run.py --L 12 --n 20 --seed 9004 --tmax 20 --out quick/typ_L12.npz >/dev/null
    python3 analyze.py quick/ed_L8.npz quick/ed_L10.npz quick/ed_L12.npz
    python3 an_hole.py quick/ed_L10.npz quick/ed_L12.npz
    python3 an_typ.py 'quick/typ_L*.npz'
    echo "Expected (W=0.5): t_I ~ 2.2, 7.2, 22 at L=8,10,12; t_C,return ~ 3.5, 9.4, 14.4; tau_E(L=12) ~ 3.9;"
    echo "tail+hole prediction within ~10% of t_I at L=12; h0 ~ 7e-3 (L=10), 2.7e-3 (L=12)."
    ;;
  *) echo "usage: $0 tables|quick"; exit 1;;
esac
