#!/bin/bash
#SBATCH --partition=node
#SBATCH --ntasks=128
#SBATCH --mem=220G
#SBATCH --time=01:00:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the source checkout}"
source scripts/env-sanya.sh
product_root=${1:?supply the private product root}
test -s "$product_root/full-20m/surface-poses.h5"
cargo build --release --features mpi,plot --bin decode-hour --bin focus-disk --bin audit-disk --bin plot-disk -j8
if [[ ${2:-} == --decode ]]; then
    mpirun -launcher slurm -bind-to core -np 128 target/release/decode-hour "$product_root" --full-20m
fi
mpirun -launcher slurm -bind-to core -np 128 target/release/focus-disk "$product_root"
target/release/audit-disk "$product_root"
target/release/plot-disk "$product_root"
