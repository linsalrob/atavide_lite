#!/bin/bash
#SBATCH --job-name=VAMB
#SBATCH --time=1-0
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH --mem-per-cpu=1800M
#SBATCH -o slurm_output/vamb_slurm/map_reads-%A_%a.out
#SBATCH -e slurm_output/vamb_slurm/map_reads-%A_%a.err

# Run the minimap section for each of the groups


set -euo pipefail

# derive thread counts from the allocation, never hardcode them
THREADS=${SLURM_CPUS_PER_TASK:-18}
trap 's=$?; echo "$0: Error on line "$LINENO": $BASH_COMMAND"; exit $s' ERR

# test we have atavide_lite conda installed, and then activate it
eval "$(conda shell.bash hook)"
"$HOME/GitHubs/atavide_lite/pawsey_lib/check_atavide_lite_env.sh"
ATAVIDE_CONDA="/scratch/$PAWSEY_PROJECT/$USER/software/miniconda3/atavide_lite"
conda activate $ATAVIDE_CONDA

if [[ ! -e DEFINITIONS.sh ]]; then
	echo "Please create a DEFINITIONS.sh file with SOURCE, FILEEND, HOSTREMOVED" >&2
	exit 2;
fi

source DEFINITIONS.sh

# VAMBDIR=vamb_crass
VAMBDIR=vamb_groups


if [[ ! -e $VAMBDIR ]]; then
	echo "$VAMBDIR does not exist. Please check which directory you want to process" >&2;
	exit 2;
fi

for INF in $(find $VAMBDIR -name contigs.fna.gz); do
	OUTDIR=`dirname $INF`;
	echo "Running minimap on the contigs in $OUTDIR" >&2;

	# uncompress the fasta file to a temp file
	temp_fasta=$(mktemp --suffix=.fasta)
	gunzip -c "$INF" > "$temp_fasta"

	R1=$(head -n $SLURM_ARRAY_TASK_ID R1_reads.txt | tail -n 1)
	R2=${R1/_R1/_R2}
	BAM=${R1/$FILEEND/.bam}

	if [[ ! -e $OUTDIR/mapped_reads/$BAM ]]; then
		mkdir --parents $OUTDIR $OUTDIR/mapped_reads 
		mkdir --parents $OUTDIR/mapped_reads

		if [[ ! -e $OUTDIR/contigs.mmi ]]; then
			minimap2 -I100G -d $OUTDIR/contigs.mmi $OUTDIR/contigs.fna.gz
		fi

		minimap2 -t "$THREADS" -N 5 -ax sr $OUTDIR/contigs.mmi --split-prefix mmsplit$$ $HOSTREMOVED/$R1 $HOSTREMOVED/$R2 \
			| samtools view -F 3584 --threads 16  | samtools view -b -T "$temp_fasta" | samtools sort -@ 16 -o $OUTDIR/mapped_reads/$BAM -
		samtools index $OUTDIR/mapped_reads/$BAM
	else
		echo "Skipped $OUTDIR/mapped_reads/$BAM as it already exists" >&2;
	fi
	rm -f "$temp_fasta"
done
