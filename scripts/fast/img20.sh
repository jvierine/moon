#!/usr/bin/env bash
# 20 Oct 2022 full-session (6400 s) footprint and limb images of the single tracked field, focused with the
# disc-outline Doppler phase (outline-phase.h5; LO 5.745 Hz). Delay bias starts at DB (s) and is then calibrated on
# LROC as for 18 Oct. Usage: img20.sh OUT POL DB SET...   SET = "" (footprint) and/or "-ext" (limb). One job per chunk.
out=$1; pol=$2; db=$3; shift 3; C=/pub/data_other/juha/fast/centres; PH=/pub/data_other/juha/fast/root-20221020/outline-phase.h5
export PATH=/opt/slurm/slurm-22.05.11/bin:$PATH
for set in "$@"; do
  [ "$set" = none ] && set=""
  for c in $C/20221020-A$set-chunks/chunk-*.h5; do
    k=A$set-$pol-$(basename $c .h5); mkdir -p $out/logs
    sbatch -p node -N1 -n${NP:-16} --mem=${MEM:-230G} -t 900 -J o20 -o $out/logs/$k.log \
      --wrap "NP=${NP:-16} $HOME/fast/focus.sh 20221020 $out/$pol/A --centres $c --phase $PH --look-seconds 6400 --cell-km 0.25 --cells 400 --sub 4 --echo-dataset ${pol}_echo --delay-bias $db" > /dev/null
  done
done
