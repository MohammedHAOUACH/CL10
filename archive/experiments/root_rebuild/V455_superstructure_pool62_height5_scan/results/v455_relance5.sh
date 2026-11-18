#!/bin/bash
# V455 relance6 — garde de residence GPU 0 seule (le desktop est un
# compute-app permanent sur GPU 0 : la garde apps==0 etait fautive).
cd /home/yo/Desktop/code/CL10/archive/experiments/root_rebuild/V455_superstructure_pool62_height5_scan
R=results
while :; do
  free_mb=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0)
  v456=$(pgrep -f V456_moteur | grep -v pgrep | head -1)
  if [ -z "$v456" ] && [ "$free_mb" -ge 20000 ]; then break; fi
  sleep 60
done
echo "GO $(date) gpu0_free=$free_mb v456=$(pgrep -f V456_moteur | grep -v pgrep | head -1)" >> $R/v455_relance5_watch.log
/home/yo/Desktop/code/CL10/.venv/bin/python V455_superstructure_pool62_height5_scan.py > $R/v455_officiel_relance5.log 2>&1
echo "V455_RC=$? $(date)" >> $R/v455_relance5_watch.log
