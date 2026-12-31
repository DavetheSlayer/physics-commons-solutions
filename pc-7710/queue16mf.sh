#!/bin/bash
cd /workspace/pc-solve-dec31/pc-7710
for j in "-1.0 stripe8" "-1.0 cluster" "-2.0 stripe8" "-2.0 cluster" "-1.5 stripe8" "-1.5 cluster" "-0.5 stripe8" "0.0 stripe8"; do
  set -- $j; V=$1; init=$2; tag="m16x4_V${V}_${init}"
  while true; do
    av=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
    n=$(pgrep -fc "dmrg_ehm2.py --Lx 16")
    if [ "$av" -gt 800 ] && [ "$n" -lt 2 ]; then break; fi
    sleep 60
  done
  nohup nice -n 19 python3 -u dmrg_ehm2.py --Lx 16 --V $V --Nel 56 --chis 100,200 --init $init --tag $tag --out scan16mf.jsonl --sweeps 8 --edgemf 0.875 > logs/$tag.log 2>&1 &
  sleep 5
done
wait
echo QUEUE_DONE
