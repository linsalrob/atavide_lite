#!/bin/bash
#SBATCH --job-name=sankey_plot
#SBATCH --time=0-1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem-per-cpu=1800M
#SBATCH -o slurm_output/sankey_plot-%j.out
#SBATCH -e slurm_output/sankey_plot-%j.err

set -euo pipefail

export PYTHONPATH=$PYTHONPATH:~/GitHubs/atavide_lite
python ~/GitHubs/atavide_lite/bin/sankey_plot.py -r R1_reads.txt  --paired -v

