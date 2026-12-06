#!/bin/bash
# Run any step of the pipeline as a job on Koa's class partition. Examples, from the project folder:
#   sbatch scripts/koa_run.slurm setup                                  # once: make .venv
#   sbatch scripts/koa_run.slurm python scripts/05_download_reads.py --marker COI
#   sbatch scripts/koa_run.slurm Rscript scripts/07_make_asvs.R COI
# Python steps use .venv; Rscript steps use Koa's R + Bioconductor module (it includes DADA2).
# The software modules only exist on the compute nodes, so even setup runs as a job.
# Output goes to data/logs/<job number>.log.

#SBATCH --job-name=ics691g
#SBATCH --partition=ics691g
#SBATCH --account=ics691g
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --output=data/logs/%j.log

set -euo pipefail
PYTHON_MODULE=lang/Python/3.13.5-GCCcore-14.3.0
R_MODULE=bio/R-bundle-Bioconductor/3.15-foss-2022a-R-4.2.1

echo "Job $SLURM_JOB_ID on $(hostname): $*"
if [[ "$1" == "setup" ]]; then
    module load $PYTHON_MODULE
    python3 -m venv .venv
    .venv/bin/python -m pip install -r requirements.txt
elif [[ "$1" == "Rscript" ]]; then
    module load $R_MODULE
    "$@"
else
    module load $PYTHON_MODULE   # .venv's Python lives inside this module
    shift                        # drop the word "python"
    .venv/bin/python "$@"
fi
