#!/bin/bash
# usage: runmem.sh logfile cmd...  ; runs with nice 19, 1 thread, records peak RSS
log=$1; shift
export OPENBLAS_NUM_THREADS=${THREADS:-1} OMP_NUM_THREADS=${THREADS:-1} MKL_NUM_THREADS=${THREADS:-1}
nice -n 19 "$@" > $log 2>&1 &
P=$!; m=0
while kill -0 $P 2>/dev/null; do x=$(ps -o rss= -p $P 2>/dev/null | tr -d ' '); if [ -n "$x" ] && [ "$x" -gt "$m" ]; then m=$x; fi; sleep 1; done
echo "peakRSS_MB=$((m/1024))" >> $log
