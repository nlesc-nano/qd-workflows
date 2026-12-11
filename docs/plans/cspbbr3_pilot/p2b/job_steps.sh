#!/bin/bash
#SBATCH -J pvk_p2b_steps
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem-per-cpu=4G
#SBATCH -t 03:00:00
#SBATCH --array=0-47
#SBATCH -o slurm-steps-%A_%a.out
set -eo pipefail
P2=/scratch/iinfante/cspbbr3_p2b
cd $P2/steps
export QDB=$P2/QDB QDB_REV=c304ac6 PYTHONPATH=$P2/QDB/src:$P2 OMP_NUM_THREADS=1 STEPS_MMAX=600
$HOME/.conda/envs/qd-builder/bin/python -u $P2/steps_pvk.py build tasks.json res 1 $SLURM_ARRAY_TASK_ID/48 $P2/res/dots.json 2>&1 | grep -v -i warn
