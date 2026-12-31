#!/bin/bash
# Regenerate all data (typicality seeds fixed: seed=0) and tables. Long: hours on a busy machine.
set -e
cd "$(dirname "$0")"; mkdir -p data_repro
TF=0.2,0.4,0.6,0.8,1,1.5,2,2.5,3,4,5,6,7,8,9,10,12,14,16,18,20,22,24,26,28,30,35,40,45,50
while read L R TM J A; do
  # files made by the first sweep used --dt 2 and a shorter fine grid; the dt only changes output times
  nice -n 19 python3 ladder.py --L $L --J $J --alpha $A --R $R --tmax $TM --dt 4 --tfine $TF --out data_repro/L${L}_J${J}_a${A}_R${R}_T${TM}.npz
done < runs.txt
declare -A N=([12]=800 [16]=600 [24]=400 [32]=300 [40]=200)
while read L J; do nice -n 19 python3 ising_large.py --L $L --J $J --n ${N[$L]} --out data_repro/ising_L${L}_J${J}.npz; done < runs_ising.txt
echo "data in data_repro/; compare with data/ via summarize.py / thalf.py / residual.py"
