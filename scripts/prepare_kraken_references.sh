
#!/usr/bin/env bash

# Prepare Crithidia reference genomes for Kraken2.
# Adds NCBI taxonomy IDs to FASTA headers.

set -euo pipefail

# Locate project root.
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

INPUT_DIR="$ROOT_DIR/references/crithidia"
OUTPUT_DIR="$ROOT_DIR/references/kraken_ready"

mkdir -p "$OUTPUT_DIR"

# Prepare a reference genome for Kraken2.
prepare_genome() {
    local accession="$1"
    local species="$2"
    local taxid="$3"

    # Find the downloaded genome.
    local input
    input=$(find "$INPUT_DIR" -type f \
        -name "${accession}_*genomic.fna" \
        -print -quit)

    if [[ -z "$input" || ! -s "$input" ]]; then
        echo "ERROR: Genome not found for $species" >&2
        exit 1
    fi

    local output="$OUTPUT_DIR/${species}.fna"

    echo "Preparing $species (TaxID: $taxid)"

    # Annotate each scaffold with the NCBI taxonomy ID.
    awk -v taxid="$taxid" -v prefix="$species" '
    /^>/ {
        id = $1
        sub(/^>/, "", id)
        print ">" prefix "_" id "|kraken:taxid|" taxid
        next
    }
    { print }
    ' "$input" > "$output"

    # Verify that every scaffold has the correct TaxID.
    local count
    local annotated

    count=$(grep -c '^>' "$output")
    annotated=$(grep -c "|kraken:taxid|${taxid}$" "$output")

    if [[ "$count" -eq 0 || "$count" -ne "$annotated" ]]; then
        echo "ERROR: Reference validation failed" >&2
        exit 1
    fi

    echo "Scaffolds: $count"
    echo "First header:"
    grep -m 1 '^>' "$output"
    echo
}

# Prepare both Crithidia genomes.
prepare_genome "GCA_900240985.1" "bombi" "288676"
prepare_genome "GCA_900240875.1" "expoeki" "796354"

echo "Both Kraken2 references prepared successfully."
