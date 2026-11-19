#!/bin/bash
# V455-bis (ADDENDA V455-4) — consommation de la reserve 62^5 du
# PLI DE CLOTURE O8, ordre auteur « fait les » puis « ne fait pas
# de benchmark utilise le gpu » (+ « utilise le gpu et sa vram,
# menage la RAM occupee par strata »). Protocole plie INTACT ;
# GPU substitue 0 (motif V455-2 : strata de l'auteur sur GPU 1).
# Garde de residence (lecon V456-3 : motif EXACT incluant
# l'interprete ; AUCUN surveillant ne porte ce motif) : aucun
# python V455 resident ET GPU 0 >= 20 000 MiB libres (le desktop
# est un compute-app permanent — jamais apps==0).
cd /home/yo/Desktop/code/CL10/archive/experiments/root_rebuild/V455_superstructure_pool62_height5_scan
R=results
while :; do
  busy=$(pgrep -f "/bin/python V455_" | grep -v pgrep | head -1)
  free_mb=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0)
  if [ -z "$busy" ] && [ "$free_mb" -ge 20000 ]; then break; fi
  sleep 60
done
echo "GO $(date) gpu0_free=$free_mb" >> $R/v455_reserve_watch.log
/home/yo/Desktop/code/CL10/.venv/bin/python V455_superstructure_pool62_height5_scan.py > $R/v455_officiel_reserve1.log 2>&1
echo "V455_RESERVE_RC=$? $(date)" >> $R/v455_reserve_watch.log
