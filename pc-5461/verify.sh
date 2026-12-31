#!/bin/bash
# Verification for the PC-5461 package.
#  1) independent full-basis check of the solver (about 1 min)
#  2) reproduction of the #7427 early-time coefficient with the exact trace on L=7 (about 30 min on a loaded machine)
#  3) regenerate every quoted number from data/*.npz into results_tables.md (about 1 min)
set -e
cd "$(dirname "$0")"
python3 verify_dense.py | grep -v -i warn | tail -6
[ "$1" = "--quick" ] || python3 verify_early.py
bash make_tables.sh
echo "tables regenerated: results_tables.md"
