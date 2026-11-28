#!/bin/bash
#SBATCH --job-name=moon-focus-hour
#SBATCH --partition=node
#SBATCH --nodes=1
#SBATCH --ntasks=128
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --mem=96G
#SBATCH --time=00:45:00
set -euo pipefail
source scripts/env-sanya.sh
product_root=${1:?Supply the product root containing focused-hour/geometry.h5}
compute_binary_root=${MOON_BINARY_ROOT:-target/release}
mpirun -launcher slurm -bind-to core -np "$SLURM_NTASKS" "$compute_binary_root/decode-hour" "$product_root"
mpirun -launcher slurm -bind-to core -np "$SLURM_NTASKS" "$compute_binary_root/focus-hour" "$product_root"
