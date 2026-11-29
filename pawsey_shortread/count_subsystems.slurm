#!/bin/bash
#SBATCH --job-name=CountSS
#SBATCH --time=0-1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem-per-cpu=1800M
#SBATCH -o slurm_output/count_ss-%j.out
#SBATCH -e slurm_output/count_ss-%j.err


if [[ ! -e DEFINITIONS.sh ]]; then
	echo "Please create a DEFINITIONS.sh file with SOURCE, FILEEND, HOSTREMOVED" >&2
	exit 2;
fi

source DEFINITIONS.sh

export PYTHONPATH=$PYTHONPATH:$HOME/GitHubs/atavide_lite
python ~/GitHubs/atavide_lite/bin/count_subsystems.py -d mmseqs -n $SAMPLENAME
find subsystems -type f -exec pigz {} \;
