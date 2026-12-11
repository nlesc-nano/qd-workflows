#!/bin/bash
#SBATCH -J pvk_p2b_sgen
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem-per-cpu=4G
#SBATCH -t 03:00:00
#SBATCH -o slurm-sgen-%j.out
# Layer-step states between the p2b Wulff dots (QD_builder c304ac6): steps and states, then 40 Wulff cuts rebuilt by
# the plane route (same key as the scan?).
set -eo pipefail
P2=/scratch/iinfante/cspbbr3_p2b
mkdir -p $P2/steps && cd $P2/steps
export QDB=$P2/QDB QDB_REV=c304ac6 PYTHONPATH=$P2/QDB/src:$P2 OMP_NUM_THREADS=1
PY=$HOME/.conda/envs/qd-builder/bin/python
cat $P2/res/rows_*of48.jsonl > $P2/res/rows_all.jsonl
$PY -u $P2/steps_pvk.py gen $P2/cuts_1_2000.json $P2/res/rows_all.jsonl $P2/res/lineage.json tasks.json 4
$PY -u $P2/steps_pvk.py check $P2/cuts_1_2000.json $P2/res/rows_all.jsonl 40 check 2>&1 | grep -v -i warn
