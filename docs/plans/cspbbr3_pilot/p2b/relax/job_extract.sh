#!/bin/bash
#SBATCH -J symx_extract
#SBATCH -p general
#SBATCH --qos=test
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=96G
#SBATCH -t 00:10:00
#SBATCH -o /scratch/iinfante/software/extract-%j.log
# MACE-MH-1 omat_pbe head -> symmetrix json for H C O P Br Cs Pb (as Snellius mh1-omat_pbe-H-C-O-P-Br-Cs-Pb.json)
set -eo pipefail
export LD_LIBRARY_PATH=$HOME/.conda/envs/qdw-compute/lib:$LD_LIBRARY_PATH OMP_NUM_THREADS=8
mkdir -p /scratch/iinfante/software/mace_models && cd /scratch/iinfante/software/mace_models
/scratch/iinfante/software/symx-env/bin/symmetrix_extract_mace -m /scratch/iinfante/escience/qdw-test/models/macemh1model -H omat_pbe -s H C O P Br Cs Pb -o mh1-omat_pbe-H-C-O-P-Br-Cs-Pb.json
ls -la
