#!/bin/bash
# scan_pt.sh N NM "S bs lf" ...
cd /workspace/pc-solve-dec31/pc-1467
N=$1; NM=$2; shift 2
for p in "$@"; do set -- $p; S=$1; bs=$2; lf=$3
  tag=N${N}_S${S}_b${bs}_l${lf}
  [ -f scan/$tag.done ] && continue
  python3 mkin.py $N $S $bs $lf scan/$tag.in > scan/$tag.info
  ./vmc_perm scan/$tag.in 0 $RANDOM $NM 1 50 scan/$tag.out 2> scan/$tag.err
  python3 -c "
import numpy as np; e=np.loadtxt('scan/$tag.out')[:,0]; nb=20; L=len(e)//nb*nb; b=e[:L].reshape(nb,-1).mean(1)
print('$tag', e.mean(), b.std(ddof=1)/np.sqrt(nb), len(e))" >> scan/summary_N$N.txt
  touch scan/$tag.done
done
