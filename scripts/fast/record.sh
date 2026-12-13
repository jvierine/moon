#!/usr/bin/env bash
# Archive only measured corrections, geometry, centre lists and replay instructions.
set -euo pipefail
src=${1:?FAST source root}
gap=${2:?gap run}
archive=${3:?new archive path}
[[ ! -e $archive ]]
export COPYFILE_DISABLE=1 LC_ALL=C
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
r=$tmp/record
mkdir -p "$r/centres/20221018-one" "$r/gap"
cp "$(dirname "$0")"/{HANDOVER.md,README.md,*.sha256,delay-bias-20221018.txt,*.slurm,check-plato.cjs,replay.sh,native.sh,record.sh} "$r/"
cp "$src/centres/20221020-A.h5" "$r/centres/"
cp "$src/centres/20221018-one/windows.txt" "$r/centres/20221018-one/"
cp -R "$gap"/{centres,law-20221018.h5,law-20221020.h5,tasks.txt,windows.txt,delay-bias-20221018.txt} "$r/gap/"
for day in 20221018 20221020; do
  phase=reg-phase-s1.h5
  if [[ $day == 20221020 ]]; then phase=outline-phase.h5; fi
  mkdir "$r/root-$day"
  cp "$src/root-$day"/{sector-states.h5,scattering-law.h5,"$phase"} "$r/root-$day/"
  if [[ $day == 20221020 ]]; then names=A; else names=$(awk '{print $1}' "$r/centres/20221018-one/windows.txt"); fi
  for name in $names; do
    for ext in '' -ext; do
      dir=centres/$day-$name$ext-chunks
      mkdir "$r/$dir"
      for f in "$src/$dir"/chunk-*.h5; do
        cp "$f" "$r/$dir/"
        for pol in oc sc; do echo "$day $name $pol $dir/${f##*/}" >> "$r/focus.txt"; done
      done
    done
  done
done
git rev-parse HEAD > "$r/commit.txt"
(cd "$r"; find . -type f ! -name SHA256SUMS | sort | xargs shasum -a 256 > SHA256SUMS)
tar -cJf "$tmp/save.xz" -C "$tmp" record
[[ $(wc -c < "$tmp/save.xz") -le 2000000 ]]
mv "$tmp/save.xz" "$archive"
