#!/bin/bash
#SBATCH -J pvk_p2_scan
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --mem-per-cpu=3G
#SBATCH -t 06:00:00
#SBATCH -o slurm-%j.out
set -eo pipefail
cd /scratch/iinfante/cspbbr3_p2
export QDB=/scratch/iinfante/escience/qdw-test/QD_Builder
export PYTHONPATH=$QDB/src OMP_NUM_THREADS=1
PY=$HOME/.conda/envs/qd-builder/bin/python
[ -s cuts_1_2000.json ] || $PY -u enum_cuts_pvk.py 1 2000 cuts_1_2000.json
$PY -u scan_pvk.py cuts_1_2000.json res 32 2>&1 | grep -v -i warn
$PY -u lineage_pvk.py cuts_1_2000.json res
