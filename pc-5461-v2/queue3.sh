#!/bin/bash
# v2 queue: each line "L R tmax J alpha single(0/1) threads dt" -> v2/data/L{L}_J{J}_a{A}_R{R}_T{tmax}.npz
cd /workspace/pc-solve-dec31/pc-5461
TF=0.2,0.4,0.6,0.8,1,1.5,2,2.5,3,4,5,6,7,8,9,10,12,14,16,18,20,22,24,26,28,30,35,40,45,50,60,70,80,90,100
while read L R TM J A SG TH DT SD; do
  [ -z "$L" ] && continue
  case "$L" in \#*) continue;; esac
  f=v2/data/L${L}_J${J}_a${A}_R${R}_T${TM}_s${SD:-0}.npz
  [ -f $f ] && continue
  while [ $(free -m | awk '/Mem/{print $7}') -lt 800 ]; do sleep 60; done
  X=""; [ "$SG" = "1" ] && X="--single"
  echo "$(date +%T) start $f" >> v2/logs/queue.log
  nice -n 19 python3 ladder.py --L $L --J $J --alpha $A --R $R --tmax $TM --dt ${DT:-4} --tfine $TF --threads ${TH:-1} $X --seed ${SD:-0} --out $f 2>>v2/logs/$2.err
  echo "$(date +%T) done $f" >> v2/logs/queue.log
done < $1
