#!/bin/bash
#SBATCH -J pvk_p2b_scan
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem-per-cpu=4G
#SBATCH -t 02:00:00
#SBATCH --array=0-47
#SBATCH -o slurm-%A_%a.out
# CsPbBr3 dense Wulff scan with QD_builder c304ac6 (Pb shared-corner rule, hemidirected halide sites,
# envelope Cs removal); same cuts as p2 (cuts_1_2000.json); 48 shards of one core.
set -eo pipefail
cd /scratch/iinfante/cspbbr3_p2b
export QDB=/scratch/iinfante/cspbbr3_p2b/QDB QDB_REV=c304ac6
export PYTHONPATH=$QDB/src OMP_NUM_THREADS=1
$HOME/.conda/envs/qd-builder/bin/python -u scan_pvk.py cuts_1_2000.json res 1 $SLURM_ARRAY_TASK_ID/48 2>&1 | grep -v -i warn
