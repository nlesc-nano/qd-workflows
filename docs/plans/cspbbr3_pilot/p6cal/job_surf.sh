#!/bin/bash
#SBATCH -J pvk_surf
#SBATCH -p genoa
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 01:00:00
#SBATCH -o slurm-surf-%j.out
cd ~/cspbbr3/p6cal
$HOME/software/mlip-bench/bin/python -u surface.py
