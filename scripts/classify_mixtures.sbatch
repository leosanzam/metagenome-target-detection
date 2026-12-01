#!/usr/bin/env bash
#SBATCH --job-name=kraken_mixtures
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/mixtures_%j.out
#SBATCH --error=logs/mixtures_%j.err

set -euo pipefail

# Always submit from the repository root.
cd "${SLURM_SUBMIT_DIR:?Submit from repository root}"

# Activate our Conda environment.
module load miniconda3/py39_4.12.0
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate meta-detect

DB="kraken_db/crithidia"
INPUT="simulated/mixtures"
OUTPUT="results/kraken/mixtures"

mkdir -p "$OUTPUT"

# Verify database files.
for file in hash.k2d opts.k2d taxo.k2d; do
    test -s "$DB/$file" || {
        echo "Missing Kraken2 database file: $file" >&2
        exit 1
    }
done

# Classify each parasite abundance condition.
for count in 0 10 100 1000; do
    SAMPLE="spike_${count}"

    R1="$INPUT/${SAMPLE}_R1.fastq"
    R2="$INPUT/${SAMPLE}_R2.fastq"

    if [[ ! -s "$R1" || ! -s "$R2" ]]; then
        echo "Missing FASTQ files for $SAMPLE" >&2
        exit 1
    fi

    echo "Classifying $SAMPLE"

    kraken2 \
        --db "$DB" \
        --threads "${SLURM_CPUS_PER_TASK:-4}" \
        --paired \
        --report "$OUTPUT/${SAMPLE}.report" \
        --output "$OUTPUT/${SAMPLE}.kraken" \
        "$R1" "$R2"

    echo "Completed $SAMPLE"
done

echo "Get mixed fool!"

