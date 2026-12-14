#!/bin/bash
#SBATCH --job-name=fast-raw
#SBATCH --partition=node
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:20:00
set -euo pipefail
: "${FAST_DATA:?}" "${FAST_RAW:?}" "${FAST_RUN:?}" "${DAY:?}" "${STAGE:?}" "${LAST:?}" "${DELAY_MODEL:?}"
i=${SLURM_ARRAY_TASK_ID:?}
printf -v raw '%s/raw/raw-%04d.h5' "$FAST_RUN" "$i"
printf -v echo '%s/echoes/rank-%03d.h5' "$FAST_RUN" "$i"
echo "$(date -u) $DAY $STAGE file $i of $LAST on $(hostname)"
export LD_LIBRARY_PATH="$HOME/opt/moon:/opt/soft/Anaconda3/lib:${LD_LIBRARY_PATH:-}"
bin=${FAST_DECODER:?Set FAST_DECODER to the installed Rust decoder}
case "$STAGE" in
unpack)
  shopt -s nullglob
  files=("$FAST_RAW/$DAY"SYISRFASTMoon/*IQmtr_filenum"$i"-*.mat)
  [[ ${#files[@]} == 1 ]]
  [[ -s "$raw" ]] || "$bin" unpack "${files[0]}" "$raw"
  ;;
decode|off-echo)
  printf -v old '%s/shards/%s/shard-%04d.h5' "$FAST_DATA" "$DAY" "$i"
  [[ -s "$echo" ]] || "$bin" "$STAGE" "${FAST_UNPACKED:-$FAST_RUN/raw}" "$i" "$LAST" "$old" "$DELAY_MODEL" "$DAY" "$echo"
  ;;
*) exit 2 ;;
esac
echo "$(date -u) finished $DAY $STAGE file $i"
