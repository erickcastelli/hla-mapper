# hla-mapper v5.0b

**Author:** Erick C. Castelli, from Unesp/Brazil ([erick.castelli@unesp.br](mailto:erick.castelli@unesp.br))
  
**Publication Citation:** Castelli EC et al. *An application to optimize the mapping of HLA sequences produced by massively parallel sequencing procedures.* **Human Immunology**, Vol 79, Issue 9, Sept 2018, Pages 678–684.

---

## 🧬 What is hla-mapper 5?

`hla-mapper 5` is a comprehensive toolkit for high-resolution HLA analysis across multiple sequencing platforms. 

It supports:
* **Illumina** Whole-Genome (WGS) and Whole-Exome (WES) data
* **Oxford Nanopore Technologies (ONT)** long-read data (R10.4.1)
* Targeted sequencing from commercial **HLA typing kits** and **in-house methods** using Illumina

`hla-mapper 5` is an evolution of the previous alignment tool (version 4) with new features, including functions for:
* **Alignment optimization**, now including other DRB paralogues
* **Copy number estimation** for all target genes
* **Direct allele calling** in two modes, only exons (3-field) and full genotype (4-field)
* **SNP and InDel calling** within target genes, across the MHC, or based on a BED file with coordinates.


`hla-mapper 5` prioritizes re-alignment and detecting high-confidence variants (SNPs and InDels) and their haplotypes first, always in the context of the hg38 reference genome, and then uses them to determine downstream HLA alleles. Therefore, it inverts the logic usually applied by other methods.


## ⚠️ Attention

> [!IMPORTANT]
> **Check out the tutorials for analyzing different sequencing sources in the [/tutorials](./tutorials) directory.**


---

## Summary

* [What is hla-mapper?](#-what-is-hla-mapper-5)
* [Important Notes and Data Compatibility](#important-notes-and-data-compatibility)
* [List of Supported Genes](#list-of-supported-genes)
* [Installation Guide](#installation-guide)
  * [Installing using Docker](#installing-using-docker)
  * [Installing using Conda](#installing-using-conda)
  * [Installing without Conda or Docker (from source)](#installing-without-conda-or-docker-from-source)
* [Configuration](#configuration)
* [Quick Reference & Usage](#quick-reference--usage)
  * [Functions overview](#functions-overview)
  * [Step 1: Aligning Reads (`hla-mapper map`)](#step-1-aligning-reads-hla-mapper-map)
  * [Step 2: Dataset Customization (`hla-mapper customize`)](#step-2-dataset-customization-hla-mapper-customize)
  * [Step 3: Copy Number Estimation (`hla-mapper ncopy`)](#step-3-copy-number-estimation-hla-mapper-ncopy)
  * [Step 4: Allele & Variant Calling (`hla-mapper genotype`)](#step-4-allele--variant-calling-hla-mapper-genotype)
  * [Step 5: Multi-Sample VCF Generation (`hla-mapper snp`)](#step-5-multi-sample-vcf-generation-hla-mapper-snp)
* [Support](#-support)

---

## Important Notes and Data Compatibility

> [!IMPORTANT]
> **Key Operational Requirements:**
> * **Always Use Full Absolute Paths:** Always specify full absolute paths for input files, output files, and directories (e.g., `/home/user/project/output/`).
> * **No Spaces Allowed:** `hla-mapper` does not handle file names or directory paths containing blank spaces.
> * **Thread Limits:** `hla-mapper` has a built-in max limit of 20 threads per run. To adjust this, edit `int maxthreads = 20` in `main.cpp` before compilation. However, increasing this value will not increase speed. Prioritize multiple hla-mapper runs in parallel instead of increasing the number of threads.

### Compatibility & Depth Requirements
* **Data Compatibility:** Tested on Illumina WGS, Illumina WES, Oxford Nanopore R10.4.1 WGS, and commercial targeted HLA kits. *(Ion Torrent may work with adjustments but has not been officially validated)*.
* **System Requirements:** Tested on Linux (Ubuntu 22.04 / 24.04 LTS) and WSL2/Linux with Ubuntu 22. For macOS, use the Docker installation.
* **Read Depth Recommendations:**
  * **WGS & Oxford Nanopore:** Coverage $\ge$ **30x**.
  * **WES:** Coverage $\ge$ **50x**.
* **Read Length (Illumina):** Paired-end reads **> 150 bp** are strongly recommended. Reads shorter than 150 bp may introduce mapping biases.

---

## List of Supported Genes

`hla-mapper 5` optimizes read alignment across the following target genomic regions (coordinates based on `hg38`):

| Gene | Region (hg38) | Notes |
| :--- | :--- | :--- |
| **HLA-A** | `chr6:29938484-29949466` | |
| **HLA-B** | `chr6:31350229-31359092` | |
| **HLA-C** | `chr6:31266595-31274000` | |
| **HLA-E** | `chr6:30486401-30495000` | |
| **HLA-F** | `chr6:29722920-29735000` | |
| **HLA-G** | `chr6:29819310-29836558` | |
| **HLA-H** | `chr6:29887052-29891200` | |
| **MICA** | `chr6:31397711-31418315` | |
| **MICB** | `chr6:31491918-31514124` | |
| **HLA-DRA** | `chr6:32436887-32446418` | |
| **HLA-DOA** | `chr6:33002182-33012162` | |
| **HLA-DOB** | `chr6:32811288-32818800` | |
| **HLA-DRB1** | `chr6:32578769-32590326` | |
| **HLA-DRB3** | `chr6_GL000251v2_alt:3933759-3947376` | |
| **HLA-DRB4** | `chr6_GL000254v2_alt:3876486-3891949` | |
| **HLA-DRB5** | `chr6:32517093-32530537` | |
| **HLA-DQA1** | `chr6:32636717-32643200` | |
| **HLA-DQB1** | `chr6:32660031-32667132` | |
| **HLA-DQA2** | `chr6:32741364-32747215` | |
| **HLA-DQB2** | `chr6:32756252-32763614` | |
| **HLA-DPB2** | `chr6:33111851-33129686` | |
| **HLA-DPA1** | `chr6:33062262-33090728` | Grouped with HLA-DPB1 as HLA-DPAB1 block |
| **HLA-DPB1** | `chr6:33062262-33090728` | Grouped with HLA-DPA1 as HLA-DPAB1 block |
| **HLA-DMA** | `chr6:32934131-32953597` | Grouped with HLA-DMB as HLA-DM block |
| **HLA-DMB** | `chr6:32934131-32953597` | Grouped with HLA-DMA as HLA-DM block |
| **TAP1** | `chr6:32821600-32854400` | Grouped with TAP2 as TAP block |
| **TAP2** | `chr6:32821600-32854400` | Grouped with TAP1 as TAP block |
| **TNF** | `chr6:31574143-31579100` | Only used as reference for `ncopy` (not genotyped) |

[Back to Summary](#summary)

---

## Installation Guide

### Installing using Docker

Here, we assume that Docker is already installed in your system.

1. Clone the [hla-mapper GitHub repo](https://github.com/erickcastelli/hla-mapper)
```bash
git clone https://github.com/erickcastelli/hla-mapper
```


2. Enter the hla-mapper repository.
```bash
cd hla-mapper
```

3. Build the hla-mapper image. This might take a while.

For Linux, use:
```bash
docker build -t hla-mapper -f Dockerfile.txt .
or
sudo docker build -t hla-mapper -f Dockerfile.txt .
```
For macOS with M chips, use:
```bash
docker build --platform linux/amd64 -t hla-mapper -f Dockerfile.txt .
```


4. Once completed, you may run the hla-mapper Docker image like this:

For Linux, use:
```bash
docker run -it hla-mapper
or
sudo docker run -it hla-mapper
```

For macOS, use:
```bash
docker run -platform linux/amd64 -it hla-mapper
```


5. Now, type `hla-mapper`. The program should be available, with all dependencies and the database already set.
```bash
hla-mapper
```

6. By using this method, Docker has already downloaded the database, and the software is configured. There is no need to run `hla-mapper setup`


7. To run Docker with access to the host system, you may use a command like this: `/home/<your_username>` is the path to the folder where the data you want to process is, and `/data` is how you can access it inside the docker image.

For Linux:
```bash
docker run -it -v [your_folder]:/home/data hla-mapper
```

For macOS:
```bash
docker run --platform linux/amd64 -it -v [your_folder]:/home/data hla-mapper
```

[Back to Summary](#summary)





### Installing using Conda

> [!NOTE]
> This guide assumes you have **Miniconda3** installed at `/home/<your_username>/miniconda3`. Replace `<your_username>` with your Linux username.

1. Configure Bioconda channels:
```bash
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority true
```

2. Clone the `hla-mapper` repository and enter the directory:
```bash
git clone https://github.com/erickcastelli/hla-mapper
cd hla-mapper
```

3. Download and unpack the latest database:
```bash
aria2c -x 8 -s 8 -o hla-mapper_5_db_latest.zip "https://github.com/erickcastelli/hla-mapper/releases/latest/download/hla-mapper_5_db_latest.zip"
  or
wget "https://github.com/erickcastelli/hla-mapper/releases/latest/download/hla-mapper_5_db_latest.zip"

unzip hla-mapper_5_db_latest.zip
```

4. Create the Conda environment using `hla-mapper.yml`:
```bash
conda env create -f hla-mapper.yml
```

5. Build `hla-mapper`:
```bash
mkdir build && cd build
conda activate hla-mapper
cmake ../src/
make
```

6. Copy the binary to your environment's path:
```bash
cp hla-mapper /home/<your_username>/miniconda3/envs/hla-mapper/bin/
# OR globally:
# cp hla-mapper /usr/local/bin
```

7. Run setup and configure database path:
```bash
hla-mapper setup
```

8. Do not forget to activate the hla-mapper environment before using it.
```bash
conda activate hla-mapper
```

[Back to Summary](#summary)

---






### Installing without Conda or Docker (from source)

#### Dependencies Required
* **Libraries & Tools:** `boost` ($\ge$ 1.7), `cmake` ($\ge$ 3.29), `make` ($\ge$ 4.3), `zlib` ($\ge$ 1.2.13), `gcc/g++` ($\ge$ 11), `java` (17).
* **Bioinformatics Tools:** `bwa` (0.7.19), `freebayes` (1.3.10), `samtools` (1.21), `bcftools` (1.21), `STAR` (2.7.10b or 2.7.11a), `whatshap` (2.8), `HAPCUT2`, `abra2`, `minimap2` (2.31).

#### Compilation Steps
```bash
# 1. Clone repository
git clone https://github.com/erickcastelli/hla-mapper.git
cd hla-mapper

# 2. Build binaries
mkdir build && cd build
cmake ../src/
make

# 3. Download database
aria2c -x 8 -s 8 -o hla-mapper_5_db_latest.zip "https://github.com/erickcastelli/hla-mapper/releases/latest/download/hla-mapper_5_db_latest.zip"
  or
wget "https://github.com/erickcastelli/hla-mapper/releases/latest/download/hla-mapper_5_db_latest.zip"

unzip hla-mapper_5_db_latest.zip

# 4. Run interactive configuration
./hla-mapper setup
```

[Back to Summary](#summary)

---


## Configuration

`hla-mapper 5` uses a hidden configuration file stored at `~/.hla-mapper5`. If it is absent, `hla-mapper` automatically triggers setup mode. You can reconfigure paths anytime with:

```bash
hla-mapper setup
```

**Example configuration file (`~/.hla-mapper5`):**
```text
db=/home/<your_username>/apps/hla-mapper/hla-mapper_5_db_latest
samtools=/usr/bin/samtools
bwa=/usr/bin/bwa
whatshap=/home/<your_username>/miniconda3/bin/whatshap
freebayes=/usr/bin/freebayes
```

When installed via Docker, configuration is already set up.

[Back to Summary](#summary)

---

## Quick Reference & Usage

### Functions Overview

Running `hla-mapper` without flags displays all functions:

| Function | Purpose |
| :--- | :--- |
| `setup` | Configures tool dependencies and database paths. |
| `map` | Re-aligns reads to the `hg38` reference genome. |
| `customize` | Auto-configures pipeline thresholds based on your sequencing strategy. |
| `ncopy` | Detects copy number variations (CNVs) across target genes. |
| `genotype` | Performs high-resolution HLA allele assignment and SNP/InDel calling. |
| `snp` | Multi-sample variant calling without assigning HLA alleles. |
| `select` | Pre-filters HLA-like sequences from raw input datasets. |
| `database` | Updates internal database to a newer IPD-IMGT/HLA reference release. |

[Back to Summary](#summary)

---

### Step 1: Aligning Reads (`hla-mapper map`)

Run `hla-mapper map` to view parameter options, or `hla-mapper map --help` for full details.

> [!IMPORTANT]
> **When the input is a BAM file, reads must be aligned against the hg38 reference genome. We recommend the same reference used by the 1000 Genomes Project, with alternative sequences and decoys.**

> **The analysis is much faster when using a BAM file as input.**


```bash
# Re-aligning an existing BAM file
hla-mapper map -bam /path/to/your_sample.bam -sample sample_name -output /path/to/output_directory/

# Aligning raw or gzipped FASTQ files
hla-mapper map -r1 /path/to/your_sample_R1.fastq -r2 /path/to/your_sample_R2.fastq -sample sample_name -output /path/to/output_directory/

hla-mapper map -r1 /path/to/your_sample_R1.fastq.gz -r2 /path/to/your_sample_R2.fastq.gz -sample sample_name -output /path/to/output_directory/
```

> [!TIP]
> * **Multiple Samples:** Use the same `-output` folder for all samples, but provide unique `-sample` names.
> * **Platform Flags:** Add `--exome` for WES, or `--nanopore` for Nanopore data.
> * **Expanded Regions:** Add `--mhc` to include the whole MHC region, or `--chr6` for all of Chromosome 6 in the final BAM file.

#### Directory Output
Inside `/path/to/output_directory/map/`, subfolders will be generated for each sample containing:
* `.adjusted.bam` or `.adjusted.indel_realign.bam`

Use IGV to inspect the BAM files. The coordinates of each gene is [here](#list-of-supported-genes).

You can use these BAM files for any downstream analysis.


[Back to Summary](#summary)

---

### Step 2: Dataset Customization (`hla-mapper customize`)

Detects region coverage to optimize calling confidence. Highly recommended for all datasets prior to running `ncopy` or `genotype`. **However, this step is optional.**

```bash
hla-mapper customize -output /path/to/output_directory/
```

> [!TIP]
> * **You can edit the customization to meet your needs:** Check the /tutorials folder for instructions on how to do it.
> * **Using a pre-built customization:** There is a list of pre-built customizations for different sequencing platforms and methods at [customizations/](customizations/). You can use one of these, or generate your own. The ones available were tested and validated. To use a pre-built one, download it and extract its contents into your output folder. The content must be placed under `/path/to/output_directory/customize`
> * **Using a pre-existing customization:** If you have run a customization before, with samples sequenced with the same method and platform, you can copy the /customize folder and paste it into your new output folder.


[Back to Summary](#summary)


---

### Step 3: Copy Number Estimation (`hla-mapper ncopy`)

Calculates target-to-reference depth ratios across multi-sample cohorts to determine copy number variation. **This step is optional, but increases allele detection accuracy for HLA-H, HLA-DRB4, HLA-DRB3, HLA-DRB5, and MICA.**

```bash
# When you are using customization from step 2 (Recommended)
hla-mapper ncopy -output /path/to/output_directory --customized

# When not using customization from step 2
hla-mapper ncopy -output /path/to/output_directory

# Platform specific runs
hla-mapper ncopy -output /path/to/output_directory --customized --exome
hla-mapper ncopy -output /path/to/output_directory --customized --nanopore
```

#### Defining CNV Thresholds
1. Open HTML plots located in `/path/to/output_directory/ncopy/plots/` in a web browser.
2. Identify depth ratio clusters (0, 1, 2, 3, >3 copies).
3. Edit tab-separated thresholds in `/ncopy/thresholds.txt` to adjust the transitions among groups.
4. **Re-run ncopy:** After adjusting any threshold, execute the same `hla-mapper ncopy` command used before to update all output tables and plots!

![ncopy Example](images/HLA-DRB5.png)  
*Example plot showing 3 copy number clusters (0 copies ~ 0.0, 1 copy ~ 0.5, 2 copies ~ 1.0). You must edit the thresholds manually to fit the observed data.*


[Back to Summary](#summary)

---

### Step 4: Allele & Variant Calling (`hla-mapper genotype`)

It calls SNPs and InDels using FreeBayes, phasing variants via HAPCUT2. Afterward, it matches haplotypes to known HLA alleles, reporting allele combinations and how the data fit the observed variants and haplotypes. It can also detect new alleles.

```bash
# When using the customization from step 2 (recommended)
hla-mapper genotype -output /path/to/output_directory --customized

# Target specific gene
hla-mapper genotype -output /path/to/output_directory -target HLA-A --customized

# Exon/CDS region only (No customization)
hla-mapper genotype -output /path/to/output_directory

# Producing read depth plots
hla-mapper genotype -output /path/to/output_directory --customized --plots

```

#### Key Output Summary Table (`GENE.customized_calls.txt`)

| Field | Description |
| :--- | :--- |
| `Sample` | Unique sample identifier |
| `Gene` | Target gene |
| `Copy_number` | Copy number detected by `ncopy` (Default: 2) |
| `Call` | 4-field resolution allele calls (with ambiguities if present) |
| `Aggregated` | Aggregated ambiguity allele combinations |
| `Three-field` | 3-field resolution allele calls |
| `Ratio` | Ratio of variants/haplotypes fitting the allele call |
| `Mismatches` | Mismatches relative to `hg38` reference |
| `Missings` | Low-depth/missing variant sites |
| `Obs` | Observational notes on allele calls |

> [!WARNING]
> * **Missing Variants:** Discard calls with high missing variants, which are usually related to low-coverage sequencing data (read depth < 20x WGS / < 50x WES).
> * **Novel Alleles:** Ratios < 1.0 indicate potential novel alleles (reported call is the nearest match of known alleles). You can inspect the plots (flag --plots) to check out where the new mutations occurred. 
> * **Unresolved Calls:** `*unresolved` indicates complex ambiguities. Inspect individual sample VCFs and PNG diagnostic plots under `OUTPUT_FOLDER/genotype/customized/GENE/SAMPLE/plots`. By default, hla-mapper indicates samples as `*unresolved` when there are more than 10 possible allele combinations. This usually reflects an excess of missing variants due to low read depth.


> [!TIP]
> Including the `--plots` flag generates visual diagnostic charts invaluable for evaluating ambiguity or novel alleles. You can inspect the plots to resolve ambiguities, check where new variants occur, or check whether reported alleles completely fit the reads.

![plot Example](images/HLA-A_plot_Illumina_wgs.png)  
*Example: Read depth across the selected alleles, for HLA-A*

[Back to Summary](#summary)

---

### Step 5: Multi-Sample VCF Generation (`hla-mapper snp`)

While the `genotype` function produces single-sample VCF and allele calls, the `snp` function outputs combined, quality-filtered, and phased multi-sample VCF files across all targets, selected targets, based on an example VCF, or based on a BED file. It is ideal for GWAS/association studies.

```bash
# Variants within CDS, Exons, or Introns
hla-mapper snp -output /path/to/output_directory --cds
hla-mapper snp -output /path/to/output_directory --exons
hla-mapper snp -output /path/to/output_directory --introns

# Broader mapping regions (Requires --mhc or --chr6 flag during 'map' step)
hla-mapper snp -output /path/to/output_directory --mhc
hla-mapper snp -output /path/to/output_directory --chr6
```

#### Primary VCF Outputs (`/output_directory/snps/<mode>/vcf/`)
1. `combined.checked.treated.trim.minac.norm.vcf`: Filtered variant call set.
2. `combined.checked.treated.trim.minac.norm.phased.vcf`: Filtered and phased variant call set (Phased using WhatsHap).

[Back to Summary](#summary)

---

## 💬 Support

For questions, issues, or feature requests, please submit a [GitHub Issue](https://github.com/erickcastelli/hla-mapper/issues).