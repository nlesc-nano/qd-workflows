#!/bin/bash
#SBATCH -J pvk_p2b_spost
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem-per-cpu=8G
#SBATCH -t 01:00:00
#SBATCH -o slurm-spost-%j.out
set -eo pipefail
P2=/scratch/iinfante/cspbbr3_p2b
cd $P2/steps
export QDB=$P2/QDB QDB_REV=c304ac6 PYTHONPATH=$P2/QDB/src:$P2 OMP_NUM_THREADS=1 STEPS_MMAX=600
PY=$HOME/.conda/envs/qd-builder/bin/python
$PY -u $P2/steps_pvk.py collect tasks.json res $P2/res/dots.json steps
$PY -u $P2/pack_xyz.py steps_states.json res/xyz structs_steps.json
