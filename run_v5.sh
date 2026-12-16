#!/bin/bash
cd ~/ww-blast-validation
export PATH=/n/holylabs/hhealy_lab/Lab/avdarling_conda_envs/ww-blast-validation/bin:$PATH
snakemake --profile profiles/slurm --configfile config/config_v5.yaml \
  --rerun-triggers mtime --rerun-incomplete --keep-going > logs_v5/snakemake_v5.log 2>&1
echo "EXIT=$?" >> logs_v5/snakemake_v5.log
