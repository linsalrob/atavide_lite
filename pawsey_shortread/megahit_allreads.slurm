#!/bin/bash
#SBATCH --job-name=MegaHitAll
#SBATCH --partition=highmem
#SBATCH --time=4-0
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --mem-per-cpu=7500M
#SBATCH -o slurm_output/%x-%j.out
#SBATCH -e slurm_output/%x-%j.err



set -euo pipefail

# derive thread counts from the allocation, never hardcode them
THREADS=${SLURM_CPUS_PER_TASK:-128}

# MEGAHIT's default (-m 0.9) is a fraction of the whole node's memory, not of this job's
# allocation, so on a large node it can grow past the allocation and be OOM-killed. Give it
# 90% of the allocation, in bytes.
if [[ -n "${SLURM_MEM_PER_CPU:-}" && -n "${SLURM_CPUS_PER_TASK:-}" ]]; then
	MEGAHIT_MEM=$(( SLURM_MEM_PER_CPU * SLURM_CPUS_PER_TASK * 1024 * 1024 * 9 / 10 ))
else
	MEGAHIT_MEM=0.9
fi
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

find $HOSTREMOVED -name \*${FILEEND/R1/R2}

# Collect R1 and R2 lists
R1_FILES=($(find $HOSTREMOVED -name \*${FILEEND} | sort))
R2_FILES=($(find $HOSTREMOVED -name \*${FILEEND/R1/R2} | sort))
mapfile -t OTHER_FILES < <(
    comm -23 \
        <(find "$HOSTREMOVED" -name "*.fastq.gz" | sort) \
        <(find "$HOSTREMOVED" \( -name "*${FILEEND}" -o -name "*${FILEEND/R1/R2}" \) | sort)
)

# Join them into comma-separated strings
R1_JOINED=$(IFS=,; echo "${R1_FILES[*]}")
R2_JOINED=$(IFS=,; echo "${R2_FILES[*]}")
OTHER_JOINED=$(IFS=,; echo "${OTHER_FILES[*]}")

echo -e "R1 files: ${R1_JOINED}\nR2 files: ${R2_JOINED}\nOthers: ${OTHER_JOINED}" >&2


# Build the final string

FINAL_STRING=""
if [[ ! -z  "${R1_JOINED}" ]]; then
    FINAL_STRING+="-1 ${R1_JOINED} "
fi
if [[ ! -z  "${R2_JOINED}" ]]; then
    FINAL_STRING+="-2 ${R2_JOINED} "
fi
if [[ ! -z  "${OTHER_JOINED}" ]]; then
    FINAL_STRING+="-r ${OTHER_JOINED} "
fi

echo "Running megahit with the following parameters: megahit $FINAL_STRING -o megahit_output" >&2

megahit $FINAL_STRING -t "$THREADS" -m "$MEGAHIT_MEM" --continue -o megahit_all_reads



