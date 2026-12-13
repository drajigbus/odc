#!/bin/sh
# Lance la campagne d experiences de la seance 2.2 et ecrit results.csv
# Usage : ./run_experiments.sh [executable] [limite_de_temps_en_s]
EXE=${1:-./bb_cflp}
TMAX=${2:-120}
OUT=results.csv
echo "instance;parcours;branchement;vub;heur;ouvrir_d_abord;propagation;statut;obj;borne_racine;noeuds;lp;elag_borne;elag_infaisable;temps" > $OUT
echo "# GUROBI;instance;mode;statut_gurobi(2=optimal);obj;borne;noeuds;temps" > gurobi.txt
for inst in data/didactique.txt data/moyenne.txt data/grande.txt data/datacenters.txt; do
  for opts in "" "--sans-vub" "--parcours best" "--sans-heur" "--branchement premier" \
              "--branchement cout" "--zero-dabord"; do
    $EXE $inst $opts --temps $TMAX | grep '^RESULTAT' | sed 's/^RESULTAT;//' >> $OUT
  done
  $EXE $inst --temps $TMAX --gurobi | grep '^GUROBI' >> gurobi.txt
done
echo "Resultats ecrits dans $OUT (et gurobi.txt)"
