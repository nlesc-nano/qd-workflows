#!/bin/bash
#SBATCH -J pvk_sxtest
#SBATCH -p general
#SBATCH --qos=test
#SBATCH --gres=gpu:1
#SBATCH --constraint=a100
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem-per-cpu=12G
#SBATCH -t 00:10:00
#SBATCH -o /scratch/iinfante/cspbbr3_p2b/relax/slurm-sxtest-%j.out
set -o pipefail
source /etc/profile >/dev/null 2>&1; module load GCC/14.2.0 CUDA/12.8.0
export LD_LIBRARY_PATH=$HOME/.conda/envs/qdw-compute/lib:$LD_LIBRARY_PATH
export PYTHONPATH=/scratch/iinfante/qdw_tests/carbox/pylib OMP_NUM_THREADS=8 RELAX_DIR=/scratch/iinfante/cspbbr3_p2b/relax/test_sx
cd /scratch/iinfante/cspbbr3_p2b/relax
/scratch/iinfante/software/symx-env/bin/python -u relax_map_sx.py /scratch/iinfante/software/mace_models/mh1-omat_pbe-H-C-O-P-Br-Cs-Pb.json test_keys.txt sx 2>&1 | grep -v -i warn
