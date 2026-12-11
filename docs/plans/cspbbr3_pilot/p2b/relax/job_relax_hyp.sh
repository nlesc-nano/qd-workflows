#!/bin/bash
#SBATCH -J pvk_relax
#SBATCH -p general
#SBATCH --qos=regular
#SBATCH --gres=gpu:1
#SBATCH --constraint=a100
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem-per-cpu=12G
#SBATCH -t 12:00:00
#SBATCH -o slurm-relax-%j.out
# python relax_map_hyp.py on one A100: sbatch job_relax_hyp.sh DIR TASKS TAG
set -o pipefail
export LD_LIBRARY_PATH=$HOME/.conda/envs/qdw-compute/lib:$LD_LIBRARY_PATH
export PYTHONPATH=/scratch/iinfante/qdw_tests/carbox/pylib:$PYTHONPATH OMP_NUM_THREADS=8 RELAX_DIR=$1
cd /scratch/iinfante/cspbbr3_p2b/relax
$HOME/.conda/envs/qdw-compute/bin/python -u relax_map_hyp.py /scratch/iinfante/escience/qdw-test/models/macemh1model $2 $3 2>&1 | grep -v -i warn
