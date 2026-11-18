#!/bin/bash
# V456 re-run officiel POST-ADDENDA V456-2 — attend la fin de V455
# (service v455relance6sys inactif + python V455 absent), puis
# residence GPU 0 >= 20 Go libres, puis run verbatim corrige.
cd /home/yo/Desktop/code/CL10/archive/experiments/beyond_step/V456_moteur_cadran_entangling_ladder
R=results
while :; do
  v455svc=$(systemctl is-active v455relance6sys 2>/dev/null)
  v455=$(pgrep -f V455_superstructure | grep -v pgrep | head -1)
  free_mb=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0)
  if [ "$v455svc" = "inactive" ] && [ -z "$v455" ] && [ "$free_mb" -ge 20000 ]; then break; fi
  sleep 60
done
echo "GO-RERUN $(date) gpu0_free=$free_mb" >> $R/v456_rerun_watch.log
/home/yo/Desktop/code/CL10/.venv/bin/python V456_moteur_cadran_entangling_ladder.py > $R/v456_officiel_rerun.log 2>&1
echo "V456_RERUN_RC=$? $(date)" >> $R/v456_rerun_watch.log
