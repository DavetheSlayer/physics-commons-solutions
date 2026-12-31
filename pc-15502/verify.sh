#!/bin/bash
# Verification for the PC-15502 package. Runtime: a few minutes on one core.
set -e
cd "$(dirname "$0")/code"
echo "== 1. DMRG Hamiltonian vs independent exact diagonalization (12-site W=4 cylinder, 2 holes) =="
for p in "0.3 0" "0.6 20"; do set -- $p
  python3 ed.py 3 4 $1 $2 2
  python3 tjcyl.py --L 3 --W 4 --tp $1 --U $2 --nh 2 --chis 200,400 --outdir /tmp/pc15502_verify 2>/dev/null | python3 -c "import sys,json;[print('DMRG chi',json.loads(l)['chi'],'E0',json.loads(l)['E']) for l in sys.stdin if l.startswith('{\"tag')]"
done
echo "== 2. Torus ED sanity: half-filled Heisenberg limit peaks at (pi,pi) for t'=0 and (2pi/3,2pi/3) for t'=1 =="
rm -f /tmp/pc15502_heis.jsonl
python3 ed_torus.py --L1 3,3 --L2 2,-2 --tp 0 --U 20 --nh 0 --out /tmp/pc15502_heis.jsonl
python3 ed_torus.py --L1 3,3 --L2 2,-2 --tp 1 --U 20 --nh 0 --out /tmp/pc15502_heis.jsonl
python3 analyze_ed.py /tmp/pc15502_heis.jsonl | cut -c1-110
echo "== 3. Reproduce one 12-site point of the phase diagram (U=200, t'=0.25: expect S=3/2, peak theta=pi/3) =="
python3 ed_torus.py --L1 3,3 --L2 2,-2 --tp 0.25 --U 200 --nh 1
