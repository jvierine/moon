#!/bin/bash
# Larger-area coherent autofocus for weak 18 Oct dwells: complex 20 s looks of the 8 footprint patches
# of each field, then cafocus_multi.py. Usage: cfmulti18.sh OUT DWELL...
out=$1; shift; C=/pub/data_other/juha/fast/centres; S=/pub/data_other/juha/fast/cf18
for name in "$@"; do
  read _ s e < <(grep "^$name " $C/20221018-one/windows.txt)
  ph=$S/$name/start-phase.h5
  BIN=$HOME/opt/moon/fft-patch-looks.cplx NP=64 ./focus2.sh 20221018 $out/$name --centres $C/20221018-fields/$name.h5 --phase $ph --window $s $e --look-seconds 20 --cell-km 0.5 --cells 400 --sub 2 --echo-dataset oc_echo --complex < /dev/null | tail -1
  /opt/soft/Anaconda3/bin/python3 cafocus_multi.py $ph $out/$name/caf-phase.h5 $out/$name/patch-*.h5 > $out/$name-caf.log 2>&1
  tail -1 $out/$name-caf.log
done
