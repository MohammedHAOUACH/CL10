#!/bin/bash
# V456 re-run officiel POST-ADDENDA V456-2 — V455 plie (coupe sur
# ordre auteur), plus de serialisation V455 necessaire. Garde :
# GPU 0 >= 20 Go libres et AUCUN python V456 resident. NOTE
# DOSSIER (ADDENDA V456-3) : le watcher initial (v456rerunsys)
# n'a jamais demarre le run — son pgrep -f V455_superstructure
# etait empoisonne en permanence par la ligne de commande de mon
# propre moniteur mon2_v455 (qui contient ce chemin). Lecons :
# motif exact "/bin/python V45..." pour tout pgrep de garde ;
# jamais de motif partage avec les lignes de commande des
# surveillants.
cd /home/yo/Desktop/code/CL10/archive/experiments/beyond_step/V456_moteur_cadran_entangling_ladder
R=results
while :; do
  v456=$(pgrep -f "/bin/python V456_moteur" | grep -v pgrep | head -1)
  free_mb=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0)
  if [ -z "$v456" ] && [ "$free_mb" -ge 20000 ]; then break; fi
  sleep 60
done
echo "GO-RERUN $(date) gpu0_free=$free_mb" >> $R/v456_rerun_watch.log
/home/yo/Desktop/code/CL10/.venv/bin/python V456_moteur_cadran_entangling_ladder.py > $R/v456_officiel_rerun.log 2>&1
echo "V456_RERUN_RC=$? $(date)" >> $R/v456_rerun_watch.log
