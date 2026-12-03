# Metagenome Target Detection

**A reproducible prototype for detecting a user-defined organism in paired-end Illumina shotgun metagenomic reads.**

**Status (December 3, 2026):** Reference-matched proof of concept completed for *Crithidia bombi* and *Crithidia expoeki*. The general-purpose, end-to-end microbiome workflow is **not yet implemented**.

Developed for GEN 220: High Throughput Biological Data Analysis at the University of California, Riverside.

## Project question

**How does target-parasite read abundance affect the recovery of *Crithidia bombi* reads from simulated shotgun metagenomic data?**

The longer-term goal is a reusable tool that accepts paired-end FASTQ files and a chosen target organism, then produces a clear detection report. This initial study validates a narrower component of that goal: reference-based taxonomic classification and read-level evaluation against known synthetic ground truth.

The project was motivated by shotgun sequencing library preparation for a bee gut microbiome study at the UCR ExFAB Biofoundry. The original bee gut FASTQ files were **not available for this class analysis**. No public bee gut metagenomic reads were analyzed in the results reported here.

## What is currently implemented

- Downloading and preparing two public parasite reference genome assemblies.
- Simulating paired-end Illumina NovaSeq-like reads with InSilicoSeq.
- Preparing taxonomy-labeled FASTA records and building a custom Kraken2 database.
- Classifying simulated single-species and controlled two-species mixture FASTQ files.
- Creating mixtures with known target read-pair counts and per-fragment ground-truth labels.
- Using Python to compare Kraken2 read-pair assignments with ground truth.
- Exporting a TSV detection summary and a recovery figure.

**Not yet implemented:** an organism-agnostic single-command interface, read-quality preprocessing in the evaluated workflow, host depletion, real bee gut metagenome analysis, Bracken, sourmash, independent strain validation, or a comprehensive microbiome database.

## Data sources

| Organism | Assembly | NCBI TaxID | Role |
|---|---|---:|---|
| *Crithidia bombi* | `GCA_900240985.1` | `288676` | Target parasite and positive-control reads |
| *Crithidia expoeki* | `GCA_900240875.1` | `796354` | Closely related background and target-negative control |

The *C. bombi* assembly contains 206 scaffolds and the *C. expoeki* assembly contains 222 scaffolds. Both reference FASTA files were downloaded with NCBI Datasets. They are **not included in Git**.

Useful links:

- [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/)
- [*C. bombi* assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_900240985.1/)
- [*C. expoeki* assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_900240875.1/)
- [Kraken2 manual](https://github.com/DerrickWood/kraken2/wiki/Manual)
- [InSilicoSeq documentation](https://insilicoseq.readthedocs.io/)

A public *Bombus* gut shotgun sequencing run, `SRR19044773` (`PRJNA833889`), was identified as a possible **future real-data test** but was not used in the completed experiment.

## Experimental design

InSilicoSeq v2.0.1 generated **10,000 paired-end fragments per species** using its NovaSeq model and the draft genome assemblies. The `--n_reads 20000` setting represents 20,000 individual mate reads, equivalent to 10,000 R1/R2 pairs for the simulations used here.

Four synthetic samples were then constructed from the same 10,000 *C. expoeki* background pairs, with *C. bombi* fragments spiked in at defined counts:

| Sample | Background pairs | Injected target pairs | Total pairs | Target fraction |
|---|---:|---:|---:|---:|
| `spike_0` | 10,000 | 0 | 10,000 | 0% |
| `spike_10` | 10,000 | 10 | 10,010 | 0.0999% |
| `spike_100` | 10,000 | 100 | 10,100 | 0.9901% |
| `spike_1000` | 10,000 | 1,000 | 11,000 | 9.0909% |

Mate pairs remain synchronized, sequence and quality strings are preserved, and a `*_truth.tsv` file records each fragment's actual source. These samples model **two-species mixtures**, not the full diversity or chemistry of natural bee gut metagenomes.

## Reproducing the proof of concept

The commands below describe the UCR HPCC/SLURM implementation. The `.sbatch` files contain cluster-specific partition and Conda module settings and will need adaptation for other systems. Run all commands from the repository root unless stated otherwise. Perform simulation and database construction on allocated compute nodes, not shared login nodes.

### 1. Set up the software environment

```bash
git clone https://github.com/leosanzam/metagenome-target-detection.git
cd metagenome-target-detection
conda env create -f environment.yml
conda activate meta-detect
```

The tested environment included Kraken2 2.17.2, InSilicoSeq 2.0.1, fastp 1.4.0 and NCBI Datasets 18.41.1. Versions may change when Conda resolves a fresh environment. Plotting requires Matplotlib, which was added after the original environment installation.

### 2. Download reference assemblies

```bash
mkdir -p references/crithidia
datasets download genome accession \
  GCA_900240985.1 GCA_900240875.1 \
  --include genome \
  --filename references/crithidia_genomes.zip
unzip -q references/crithidia_genomes.zip -d references/crithidia
bash scripts/prepare_kraken_references.sh
```

The preparation script produces `references/kraken_ready/bombi.fna` and `references/kraken_ready/expoeki.fna`, with `|kraken:taxid|288676` and `|kraken:taxid|796354` annotations in the FASTA headers.

### 3. Build the custom Kraken2 database

At UCR HPCC, Kraken2's default taxonomy `rsync` request was refused by the remote endpoint. The working approach was to fetch NCBI taxonomy over HTTPS and **omit** `kraken2-build --download-taxonomy` from the batch script.

```bash
mkdir -p kraken_db/crithidia/taxonomy logs
curl -fL --retry 3 \
  https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz \
  -o kraken_db/crithidia/taxonomy/taxdump.tar.gz

tar -xzf kraken_db/crithidia/taxonomy/taxdump.tar.gz \
  -C kraken_db/crithidia/taxonomy \
  names.dmp nodes.dmp merged.dmp delnodes.dmp

sbatch scripts/build_kraken_db.sbatch
```

**Important:** `scripts/build_kraken_db.sbatch` must use the manually downloaded taxonomy-file check rather than the blocked `--download-taxonomy` step. It must resolve the repository path from `SLURM_SUBMIT_DIR`, because SLURM executes a copy of the script from its spool directory. Confirm the build succeeds and creates `kraken_db/crithidia/hash.k2d`, `opts.k2d`, and `taxo.k2d`.

### 4. Simulate paired-end reads

Run on a compute node with `meta-detect` activated:

```bash
mkdir -p simulated
BOMBI=$(find references/crithidia -name '*crithidia-bombi*genomic.fna' -print -quit)
EXPOEKI=$(find references/crithidia -name '*crithidia-expoeki*genomic.fna' -print -quit)

iss generate --draft "$BOMBI" --model novaseq \
  --n_reads 20000 --cpus 4 --seed 42 \
  --output simulated/crithidia_bombi_10k

iss generate --draft "$EXPOEKI" --model novaseq \
  --n_reads 20000 --cpus 4 --seed 43 \
  --output simulated/crithidia_expoeki_10k
```

Verify 10,000 reads per R1 and R2 FASTQ file before proceeding.

### 5. Classify individual reference-matched samples

```bash
mkdir -p logs results/kraken
sbatch scripts/classify_simulated.sbatch
```

Wait until the SLURM job completes successfully. The `.report` files summarize taxonomic assignments, and `.kraken` files contain the per-fragment assignments.

### 6. Create the abundance series and classify it

```bash
python scripts/create_mixtures.py \
  --background-r1 simulated/crithidia_expoeki_10k_R1.fastq \
  --background-r2 simulated/crithidia_expoeki_10k_R2.fastq \
  --target-r1 simulated/crithidia_bombi_10k_R1.fastq \
  --target-r2 simulated/crithidia_bombi_10k_R2.fastq \
  --counts 0 10 100 1000 --seed 42 \
  --output simulated/mixtures

mkdir -p logs results/kraken/mixtures
sbatch scripts/classify_mixtures.sbatch
```

After the mixture-classification job completes:

```bash
python scripts/summary_results.py
python scripts/plot_results.py
```

Outputs include `results/detection_summary.tsv`, `results/figures/detection_recovery.png`, and `results/figures/detection_recovery.svg`.

## Results

### Single-species classification checks

- *C. bombi*: 9,896 / 10,000 pairs classified as *C. bombi* (**98.96%**).
- *C. expoeki*: 9,991 / 10,000 pairs classified as *C. expoeki* (**99.91%**).
- In the pure *C. expoeki* test, one additional pair was assigned only to the genus *Crithidia*, and eight were unclassified.

### Ground-truth-verified spike-in experiment

| Injected target pairs | True positives | False negatives | False positives | Target read-pair recovery |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | N/A |
| 10 | 10 | 0 | 0 | 100.0% |
| 100 | 99 | 1 | 0 | 99.0% |
| 1,000 | 987 | 13 | 0 | 98.7% |

The lowest tested nonzero target fraction was **10 / 10,010 = 0.0999%**. All 10 injected target pairs were correctly assigned at that level. There were zero *C. bombi* false-positive pair assignments in the four tested mixtures.

![Measured target-read recovery](results/figures/detection_recovery.png)

**Interpretation:** The classifier performed well in these reference-matched, two-organism mixtures. These observations are **not** a validated limit of detection, a population-level sensitivity estimate, or evidence of parasite infection in any actual bee. The four mixtures reused the same background, and only one mixture was run at each spike-in abundance.

### Reading the summary table

`results/detection_summary.tsv` contains one row per mixture and includes the injected target count, target calls, true and false positive/negative counts, recovery percentage, and specificity percentage. Here, target recovery means the fraction of **known target-origin read pairs** assigned to TaxID `288676`. This is distinct from organism presence/absence sensitivity measured across independent biological or simulated samples.

## Known limitations

1. **Reference matching:** Synthetic reads originated from the same genome assemblies used in the Kraken2 database. Classification accuracy may decrease for unrepresented strains.
2. **Simplified background:** Only one closely related parasite served as background. Natural microbiomes contain many more taxa and potential contaminants.
3. **Single mixtures:** Each abundance was tested once. Multiple independent random seeds are needed for error bars and a statistically defensible detection threshold.
4. **Incomplete preprocessing:** The evaluated experiment did not include host-read removal, quality filtering, or a real sequencing sample.
5. **Reference database coverage:** A two-organism database cannot report the complete contents of a microbiome.
6. **Biological interpretation:** Detecting *C. bombi* DNA is not sufficient evidence of viable organisms, infection, or disease.

## Next steps for the December 9 technical report

The current results are sufficient for a documented proof of concept. The highest-value extensions, if completed and verified before the report deadline, are:

1. Add independent simulation replicates at each spike-in level and summarize sample-level detection rates with uncertainty.
2. Evaluate an alternative-strain or held-out reference to reduce reference-matching bias.
3. Test mixtures with more diverse microbial backgrounds; optionally spike synthetic target reads into a subsampled public bee gut shotgun FASTQ run.
4. Compare a sourmash sketch-based approach with Kraken2, as suggested by the course instructor, if the core validation is already documented.
5. Add optional host depletion and a configurable target/database interface for reuse beyond *Crithidia*.

Any extension not completed should be labeled explicitly as **future work**, not included among the observed results.

## Repository layout

```text
metagenome-target-detection/
├── README.md
├── environment.yml
├── metadata/
│   └── crithidia_taxonomy.tsv
├── scripts/
│   ├── prepare_kraken_references.sh
│   ├── build_kraken_db.sbatch
│   ├── classify_simulated.sbatch
│   ├── create_mixtures.py
│   ├── classify_mixtures.sbatch
│   ├── summary_results.py
│   └── plot_results.py
├── references/                 # downloaded/generated FASTA; ignored
├── simulated/                  # generated FASTQ and truth labels; ignored
├── kraken_db/                  # built Kraken2 database; ignored
├── logs/                       # SLURM logs; ignored
└── results/
    ├── detection_summary.tsv   # selected output committed
    └── figures/                # selected figures committed
```

## Reproducibility notes

The committed source code and compact results are intended to make the analysis auditable. Large reference genomes, simulated FASTQ datasets, Kraken2 indices, and SLURM logs are intentionally excluded from Git. Record exact command versions, the NCBI taxonomy download date, and final SLURM resource usage in the technical report. The simulation random seeds used here were 42 (*C. bombi*), 43 (*C. expoeki*), and 42 (mixture sampling).

## References

- [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/)
- [Kraken2](https://github.com/DerrickWood/kraken2)
- [InSilicoSeq](https://insilicoseq.readthedocs.io/)
- [GEN 220 project overview](https://biodataprog.github.io/GEN220_2026/Assignments/Project_Topics.html)

---

*Course project by Leonardo Sanchez Zamora, University of California, Riverside. The tool is a research prototype and should not be used as a validated clinical diagnostic.*
