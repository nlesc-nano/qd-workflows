#!/bin/bash
#SBATCH -J pvk_pilot
#SBATCH -p general
#SBATCH --qos=regular
#SBATCH --gres=gpu:1
#SBATCH --constraint=a100
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem-per-cpu=12G
#SBATCH -t 06:00:00
#SBATCH -o slurm-%j.out
source /scicomp/builds/Rocky/8.7/Common/software/Mamba/23.11.0-0/etc/profile.d/conda.sh
conda activate qdw-compute
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:$LD_LIBRARY_PATH
export PYTHONPATH=/scratch/iinfante/qdw_tests/carbox/pylib:$PYTHONPATH
nvidia-smi -L
# small first, ligated last
python relax_md.py /scratch/iinfante/escience/qdw-test/models/macemh1model $(ls in | sed 's/.xyz//' | grep -v '^L_' | xargs -I{} sh -c 'echo $(sed -n 1p in/{}.xyz) {}' | sort -n | awk '{print $2}') $(ls in | sed 's/.xyz//' | grep '^L_')
