#!/usr/bin/env bash
#SBATCH --job-name=kraken_build
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/kraken_build_%j.out
#SBATCH --error=logs/kraken_build_%j.err

set -euo pipefail

# Locate the repository root.
ROOT_DIR="${SLURM_SUBMIT_DIR:?SLURM_SUBMIT_DIR is not set}"
echo "Working directory: $ROOT_DIR"
cd "$ROOT_DIR"

# Initialize Conda. This is specifically for my setup but you can probably put in your own conda environment
module load miniconda3/py39_4.12.0
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate meta-detect

# Paths
DB="$ROOT_DIR/kraken_db/crithidia"
REF="$ROOT_DIR/references/kraken_ready"

mkdir -p "$DB"

# Verify that reference files exist.
for species in bombi expoeki; do
    if [[ ! -s "$REF/${species}.fna" ]]; then
        echo "ERROR: Missing ${species}.fna"
        exit 1
    fi
done

echo "Building custom Crithidia Kraken2 database"

# 1. Download NCBI taxonomy.
# We skip accession maps because our FASTA
# headers contain explicit NCBI taxonomy IDs.
# Verify manually downloaded taxonomy files
echo "Checking taxonomy files..."

for file in names.dmp nodes.dmp; do
    if [[ ! -s "$DB/taxonomy/$file" ]]; then
        echo "ERROR: Missing $file" >&2
        exit 1
    fi
done

echo "Taxonomy verified."

# 2. Add the two reference genomes.
kraken2-build --add-to-library "$REF/bombi.fna" \
    --db "$DB"

kraken2-build --add-to-library "$REF/expoeki.fna" \
    --db "$DB"

# 3. Build the database index.
kraken2-build --build \
    --threads "${SLURM_CPUS_PER_TASK:-4}" \
    --db "$DB"

# 4. Verify that the database was created.
for file in hash.k2d opts.k2d taxo.k2d; do
    if [[ ! -s "$DB/$file" ]]; then
        echo "ERROR: Missing database file $file"
        exit 1
    fi
done

echo "BOOM here's your Kraken2 database!"
