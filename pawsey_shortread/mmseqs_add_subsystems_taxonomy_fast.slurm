#!/bin/bash
#SBATCH --job-name=mmseqs_ss
#SBATCH --time=1-0
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=1800M
#SBATCH -o slurm_output/mmseqs_slurm/mmseqs_ss-%A_%a.out
#SBATCH -e slurm_output/mmseqs_slurm/mmseqs_ss-%A_%a.err


set -euo pipefail
trap 's=$?; echo "$0: Error on line "$LINENO": $BASH_COMMAND"; exit $s' ERR

# test we have atavide_lite conda installed, and then activate it
eval "$(conda shell.bash hook)"
"$HOME/GitHubs/atavide_lite/pawsey_lib/check_atavide_lite_env.sh"
ATAVIDE_CONDA="/scratch/$PAWSEY_PROJECT/$USER/software/miniconda3/atavide_lite"
conda activate $ATAVIDE_CONDA

if [[ ! -e R1_reads.txt ]]; then 
	echo "Please make a file with the R1 reads using this command:" >&2
	echo "find fastq -name \*R1\* -printf "%f\n" > R1_reads.txt" >&2;
	exit 2;
fi


if [[ ! -e DEFINITIONS.sh ]]; then
	echo "Please create a DEFINITIONS.sh file with SOURCE, FILEEND, HOSTREMOVED" >&2
	exit 2;
fi

source DEFINITIONS.sh

# NCBI taxonomy dump used by taxonkit (download_taxon_db.slurm puts it here)
export TAXONKIT_DB="${TAXONKIT_DB:-/scratch/$PAWSEY_PROJECT/$USER/Databases/NCBI/taxonomy/current}"

DBDIR=/scratch/$PAWSEY_PROJECT/$USER/Databases/uniref

if [[ $SLURM_ARRAY_TASK_ID == 1 ]]; then
	if [ ! -e $DBDIR/copying_done ]; then
		mkdir -p $DBDIR
		rclone copy A18:dbs/uniref.sqlite $DBDIR/
		touch $DBDIR/copying_done
	fi
else
	while [ ! -e $DBDIR/copying_done ]; do
		# sleep a random amount of time between 1 and 60 seconds. 
		# Hopefully this will also cause random offsets in reading the db
		sleep $(( (RANDOM % 30) + 1 ))
	done
fi



R1=$(head -n $SLURM_ARRAY_TASK_ID R1_reads.txt | tail -n 1)
BASE=${R1/$FILEEND/}

if [[ -e mmseqs/$BASE/${BASE}_tophit_report_subsystems_taxa.gz ]]; then 
	echo "mmseqs/$BASE/${BASE}_tophit_report_subsystems_taxa.gz already exists. Not overwriting" >&2;
	exit 2
fi


echo `date` "Running ~/GitHubs/atavide_lite/bin/easy_taxonomy_to_function_taxa_fast.py -f mmseqs/$BASE/${BASE}_tophit_report.gz -d $DBDIR/uniref.sqlite -o mmseqs/$BASE/${BASE}_tophit_report_subsystems_taxa" >&2
python ~/GitHubs/atavide_lite/bin/easy_taxonomy_to_function_taxa_fast.py -f mmseqs/$BASE/${BASE}_tophit_report.gz -d $DBDIR/uniref.sqlite -o mmseqs/$BASE/${BASE}_tophit_report_subsystems_taxa
echo `date` "easy_taxonomy_to_function_taxa complete" >&2

pigz mmseqs/$BASE/${BASE}_tophit_report_subsystems_taxa 

