#!/bin/bash
#SBATCH -n1 -c4 --mem=24G -t 60 -J fastlook
IFS=$'\t' read d a b l k < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" ~/fast/looks.txt)
/opt/soft/Anaconda3/bin/python3 ~/fast/looks.py "$d" "$a" "$b" "$l" ~/fast/out/$d "$k"
