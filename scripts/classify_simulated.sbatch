#!/usr/bin/env bash
#SBATCH --job-name=kraken_classify
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/classify_%j.out
#SBATCH --error=logs/classify_%j.err

set -euo pipefail

# Start from the repository root.
cd "${SLURM_SUBMIT_DIR:?Submit from the project root}"

# Activate the bioinformatics environment.
module load miniconda3/py39_4.12.0
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate meta-detect

DB="kraken_db/crithidia"
INPUT="simulated"
OUTPUT="results/kraken"

mkdir -p "$OUTPUT"

# Confirm the database exists.
for file in hash.k2d opts.k2d taxo.k2d; do
    test -s "$DB/$file" || {
        echo "ERROR: Missing database file: $file" >&2
        exit 1
    }
done

# Classify each simulated organism.
for species in bombi expoeki; do
    SAMPLE="crithidia_${species}_10k"

    R1="$INPUT/${SAMPLE}_R1.fastq"
    R2="$INPUT/${SAMPLE}_R2.fastq"

    if [[ ! -s "$R1" || ! -s "$R2" ]]; then
        echo "ERROR: Missing FASTQ files for $SAMPLE" >&2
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

    echo "Finished $SAMPLE"
done

echo "BOOM all classifications completed successfully."

