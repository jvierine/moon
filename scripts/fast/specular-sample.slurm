#!/bin/bash
#SBATCH -J FAST-central
#SBATCH -p node
#SBATCH -n1
#SBATCH --mem=1G
#SBATCH -t 00:15:00
set -euo pipefail
export LD_LIBRARY_PATH=/opt/soft/Anaconda3/lib
dir=${FAST_ROOT:?}/continuous-v1/20221018
out=${PROFILE_WORK:?}
mkdir -p "$out"
for ((i=SLURM_ARRAY_TASK_ID*8;i<(SLURM_ARRAY_TASK_ID+1)*8 && i<168;i++));do
 printf -v idx '%03d' "$i"
 f="$dir/echoes/rank-$idx.h5"
 n=$(/opt/soft/Anaconda3/bin/h5ls "$f/utc_s" | sed -r 's/.*\{([0-9]+)\}.*/\1/')
 count=$(((n+31)/32))
 tmp=$(mktemp -d "$out/.rank-$idx-XXXX")
 for field in utc_s gate_delay_s valid;do
 /opt/soft/Anaconda3/bin/h5dump -d "$field" -s 0 -S 32 -c "$count" -b LE -o "$tmp/$field" "$f" > /dev/null
 done
 for pol in oc sc;do
 /opt/soft/Anaconda3/bin/h5dump -d "${pol}_echo" -s '0,48,0' -S '32,1,1' -c "$count,800,2" -b LE -o "$tmp/$pol" "$f" > /dev/null
 test "$(stat -c %s "$tmp/$pol")" = "$((count*800*8))"
 done
 mv "$tmp" "$out/rank-$idx"
done
