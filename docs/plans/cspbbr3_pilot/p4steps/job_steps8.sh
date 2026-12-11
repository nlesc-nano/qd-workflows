#!/bin/bash
#SBATCH -J pvk_steps8
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem-per-cpu=4G
#SBATCH -t 08:00:00
#SBATCH -o slurm-%j.out
set -eo pipefail
P2=/scratch/iinfante/cspbbr3_p2
cd $P2/steps
export QDB=/scratch/iinfante/escience/qdw-test/QD_Builder
export PYTHONPATH=$QDB/src:$P2 OMP_NUM_THREADS=1 STEPS_MMAX=600
PY=$HOME/.conda/envs/qd-builder/bin/python
git -C $QDB rev-parse --short HEAD
[ -s tasks.json ] || $PY -u steps_pvk.py gen $P2/cuts_1_2000.json $P2/res/rows_0of1.jsonl $P2/res/lineage.json tasks.json 8
$PY -u steps_pvk.py build tasks.json res 8 0/1 $P2/res/dots.json 2>&1 | grep -v -i warn
$PY -u steps_pvk.py collect tasks.json res $P2/res/dots.json steps
$PY -u $P2/pack_xyz.py steps_states.json res/xyz structs_steps.json
