#!/bin/bash
#SBATCH -J v5_ctrl
#SBATCH -p hsph
#SBATCH -A hhealy_lab
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 3-00:00:00
#SBATCH -o /n/home11/avdarling/ww-blast-validation/logs_v5/controller_%j.log
#SBATCH -e /n/home11/avdarling/ww-blast-validation/logs_v5/controller_%j.log
set -uo pipefail
cd /n/home11/avdarling/ww-blast-validation || exit 1
export PATH=/n/holylabs/hhealy_lab/Lab/avdarling_conda_envs/ww-blast-validation/bin:$PATH
mkdir -p logs_v5
echo "=== v5 BLAST controller"; date
echo "db: $(grep '^db:' config/config_v5.yaml)"
snakemake --profile profiles/slurm --configfile config/config_v5.yaml \
  --cores 8 --rerun-triggers mtime --rerun-incomplete --keep-going \
  >> logs_v5/snakemake_v5.log 2>&1
echo "EXIT=$?" | tee -a logs_v5/snakemake_v5.log
date
