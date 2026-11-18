#!/bin/bash
# V455 relance5 — serialize: attendre la fin de la chaine v456 (pid 35491),
# puis verifier GPU0 seul et libre >= 20 Go, puis run officiel verbatim.
cd /home/yo/Desktop/code/CL10/archive/experiments/root_rebuild/V455_superstructure_pool62_height5_scan
R=results
echo "WATCH $(date) pidwait 35491 (chaine v456)" >> $R/v455_relance5_watch.log
pidwait 35491
sleep 30
while :; do
  free_mb=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0)
  apps=$(nvidia-smi --query-compute-apps=gpu_uuid --format=csv,noheader | grep -c f4b5dc37)
  if [ "$free_mb" -ge 20000 ] && [ "$apps" -eq 0 ]; then break; fi
  sleep 60
done
echo "GO $(date) gpu0_free=$free_mb apps=$apps" >> $R/v455_relance5_watch.log
/home/yo/Desktop/code/CL10/.venv/bin/python V455_superstructure_pool62_height5_scan.py > $R/v455_officiel_relance5.log 2>&1
echo "V455_RC=$? $(date)" >> $R/v455_relance5_watch.log
