#!/bin/bash
#SBATCH -J pvk_p2b_post
#SBATCH -p general
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem-per-cpu=8G
#SBATCH -t 01:00:00
#SBATCH -o slurm-post-%j.out
set -eo pipefail
cd /scratch/iinfante/cspbbr3_p2b
PY=$HOME/.conda/envs/qd-builder/bin/python
$PY -u lineage_pvk.py cuts_1_2000.json res
$PY -u shape_plot_pvk.py cuts_1_2000.json res
$PY -u pack_xyz.py res/dots.json res/xyz structs.json
