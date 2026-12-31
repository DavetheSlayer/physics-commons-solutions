#!/bin/bash
cd "$(dirname "$0")"
FILES=$(ls data/L*.npz | grep -v 'J2_a0_R4_T40')
( echo '# Generated tables (make_tables.sh)'; echo
  echo '## t_half of C1 (model-free lifetime; nan = never halves within tmax)'; python3 thalf.py C1 $FILES 2>/dev/null; echo
  echo '## Late-time residual C1 (t>=40), split into start rung / mirror rung / rest'; python3 residual.py 40 $FILES 2>/dev/null; echo
  echo '## alpha=0 long ladders (exact per configuration, Monte Carlo over configurations)'; python3 summarize.py 2,10,50,100,200 data/ising_L*.npz 2>/dev/null
) > results_tables.md
