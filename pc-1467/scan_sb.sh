#!/bin/bash
# coarse scan of projected cuboc1 SB family on given cluster size
N=$1; NM=$2
cd /workspace/pc-solve-dec31/pc-1467
mkdir -p scan
for S in 0.366 0.5; do for bs in 0 0.5 1; do for lf in 1.001 1.02 1.1 1.3; do
  tag=N${N}_S${S}_b${bs}_l${lf}
  [ -f scan/$tag.done ] && continue
  python3 mkin.py $N $S $bs $lf scan/$tag.in > scan/$tag.info
  ./vmc_perm scan/$tag.in 0 $RANDOM $NM 1 100 scan/$tag.out 2> scan/$tag.err
  python3 -c "
import numpy as np; e=np.loadtxt('scan/$tag.out')[:,0]; nb=20; L=len(e)//nb*nb; b=e[:L].reshape(nb,-1).mean(1)
print('$tag', e.mean(), b.std(ddof=1)/np.sqrt(nb))" >> scan/summary_N$N.txt
  touch scan/$tag.done
done; done; done
