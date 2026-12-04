# hla-mapper Tutorial: Illumina amplicons and commercial typing kits

Welcome! This tutorial guides you step-by-step through running `hla-mapper` on data from amplicons and commercial HLA typing kits using Illumina. 

---

## 📋 Prerequisites & Recommendations

> [!IMPORTANT]
> **Essential Guidelines Before You Begin:**
> * **Always Use Full Absolute Paths:** Specify full paths for all input files, output files, and directories (e.g., `/home/user/project/output/` instead of `./output/`).
> * **No Spaces:** `hla-mapper` does not support folder or file names containing spaces.
> * **Need Help?** Append `--help` to any `hla-mapper` command (e.g., `hla-mapper --help`) to view full parameter options.

### Recommended Sequencing Requirements
* **Platform Compatibility:** Tested with GenDX NGSgo-MX11-3 typing kit, and amplicons from the GeMBio lab.
* **Coverage / Read Depth:** At least **20x** depth is required; **30x** or higher is strongly recommended.
* **Read Length & Type:** Paired-end sequencing with read lengths **> 100 bp**. Shorter reads (< 100 bp) may introduce biases.

---

## 🚀 Workflow Steps

This tutorial assumes you are processing multiple samples simultaneously and already have BAM files aligned to the `hg38` reference genome.

---

### Step 1: Align Reads (`hla-mapper map`)

Run `hla-mapper map` on each sample, ensuring you point all sample runs to the **same** output directory:

```bash
# Sample 1
hla-mapper map -bam /path/to/sample_1.bam -sample sample_1 -output /path/to/output_directory

# Sample 2
hla-mapper map -bam /path/to/sample_2.bam -sample sample_2 -output /path/to/output_directory
```

> [!TIP]
> If you have access to multi-threading or high-performance computing (HPC) clusters, you can process these samples in parallel.

#### Directory Output
Inside `/path/to/output_directory/map/`, subfolders will be generated for each sample containing:
* `.adjusted.bam` or `.adjusted.indel_realign.bam`


#### Use IGV to inspect the BAM diles

You can use IGV to inspect the BAM files. 

This is the list of genes in which hla-mapper performs the read alignment optimization. 

|Gene|Region within the hg38 reference|
|---|---|
|HLA-A|chr6:29938484-29949466|
|HLA-B|chr6:31350229-31359092|
|HLA-C|chr6:31266595-31274000|
|HLA-E|chr6:30486401-30495000|
|HLA-F|chr6:29722920-29735000|
|HLA-G|chr6:29819310-29836558|
|HLA-H|chr6:29887052-29891200|
|MICA|chr6:31397711-31418315|
|MICB|chr6:31491918-31514124|
|HLA-DRA|chr6:32436887-32446418|
|HLA-DOA|chr6:33002182-33012162|
|HLA-DOB|chr6:32811288-32818800|
|HLA-DRB1|chr6:32578769-32590326|
|HLA-DRB3|chr6_GL000251v2_alt:3933759-3947376|
|HLA-DRB4|chr6_GL000254v2_alt:3876486-3891949|
|HLA-DRB5|chr6:32517093-32530537|
|HLA-DQA1|chr6:32636717-32643200|
|HLA-DQB1|chr6:32660031-32667132|
|HLA-DQA2|chr6:32741364-32747215|
|HLA-DQB2|chr6:32756252-32763614|
|HLA-DPB2|chr6:33111851-33129686|
|HLA-DPA1|chr6:33062262-33090728|
|HLA-DPB1|chr6:33062262-33090728|
|HLA-DMA|chr6:32934131-32953597|
|HLA-DMB|chr6:32934131-32953597|
|TAP1|chr6:32821600-32854400|
|TAP2|chr6:32821600-32854400|
|TNF|chr6:31574143-31579100|



---

### Step 2: Customization (`hla-mapper customize`)

Customization generates targeted BED region files, allele ambiguity rules, and motif data required for downstream analysis.

Choose **one** of the following options:

* **Option A (Reuse previous run):** Copy the `/output_directory/customize` folder from a previous run (using the same sequencing platform/method) directly into your output folder.
* **Option B (Download pre-built):** Download the customization kit for your HLA typing kit from the `customizations` directory on the `hla-mapper` GitHub repository, unzip them, and place them inside `/path/to/output_directory/`.
* **Option C (Generate new):** Run the customize command using the output directory from Step 1. You can also manually modify your customization, including or excluding regions for analysis. Check out the tutorial for that.


```bash
hla-mapper customize -output /path/to/output_directory
```

---

### Step 3: Allele Calling (`hla-mapper genotype`)

We have skipped copy number evaluation for amplicons.

Best practice involves calling alleles in two modes: **CDS-only** (variants within exons) and **customized** (variants across broader regions).

Run both commands:

```bash
# Customized mode (full regions)
hla-mapper genotype -output /path/to/output_directory --customized --plots

# CDS mode (exon regions only)
hla-mapper genotype -output /path/to/output_directory --plots
```

For each target gene, there will be a summary of all calls [GENE.cds_calls.txt or GENE.customized_calls.txt], a folder /reports with the sample-specific reports in text format, and a folder /samples with sample-specific data.

The summary file presents the best allele calls for each sample and some quality parameters. Key outputs in the summary table:

| Field | Description |
| :--- | :--- |
| `Sample` | Unique sample identifier |
| `Gene` | Target gene |
| `Copy_number` | Copy number detected by `ncopy` (Default: 2) |
| `Call` | 4-field resolution allele calls (with ambiguities if present) |
| `Aggregate` | Aggregated ambiguity allele combinations |
| `Three-field` | 3-field resolution allele calls |
| `Ratio` | Ratio of variants/haplotypes fitting the allele call |
| `Mismatches` | Mismatches relative to `hg38` reference |
| `Missings` | Low-depth/missing variant sites |
| `Obs` | Observational notes on allele calls, including alleles that cannot be differentiated |

---

The sample-specific report (at /reports) contains a detailed description of the allele pairs that were considered for the sample and how the variants and haplotypes fit them. Key outputs in the report file:

| Field | Description |
| :--- | :--- |
| `Sample` | Unique sample identifier |
| `Copy_number` | Copy number detected by `ncopy` (Default: 2) |
| `Chr` | The chromosome used for annotation |
| `Allele A` | The first allele in the combination |
| `Allele B` | The second allele in the combination |
| `Allele C` | The third allele in the combination |
| `Allele D` | The forth allele in the combination |
| `Tested_genotypes` | How many SNPs were considered for this sample and allele pair |
| `Valid_genotypes` | How many SNPs (and their haplotypes) match the allele combination |
| `Mismatches` | Mismatches relative to `hg38` reference |
| `Missed_genotypes` | Number of SNP/InDel positions with missing alleles|
| `Missed_list` | SNP/InDel position with missing alleles relative to `hg38` reference |
| `Ratio` | Ratio of Valid_genotypes/Tested_genotypes. Values < 1 might indicate new alleles |
| `Notes` | Observational notes on allele calls, including a list of alleles that cannot be differentiated |


---

Inside the sample-specific folder under /samples, many files can be useful:

| File| Description |
| :--- | :--- |
| SAMPLE.GENE.candidate_alleles_list.txt | The list of alleles that have been considered for this sample and tested regarding the variants and haplotypes |
| SAMPLE.GENE.vcf | A VCF file with the phased SNPs and InDels observed among the sample and the candidate alleles. You can inspect it in IGV. |
| SAMPLE.GENE.reference.bam | The virtual sequencing of all candidate alleles, used for the VCF above. |
| SAMPLE.GENE.phasing.log | A log indicating when the internal hla-mapper algorithm modified a phase status |
| SAMPLE.GENE.treated.vcf.log | A log indicating why some missing alleles were introduced, usually due to highly unbalanced genotypes or homozygous calls in regions with very low read depth |
| | |


---

When using `--plots`, the read depth plots for the best allele combinations will be placed under /samples/SAMPLE_NAME/plots. There, you have files that might be useful:

| File| Description |
| :--- | :--- |
| SAMPLE.<ALLELE_COMBINATION>.PNG | The plot illustrating read depth across the suggested alleles. Read peaks indicate a possible mutation that does not fit the allele. |
| SAMPLE.<ALLELE_COMBINATION>.bam | The BAM file used to generate the plot. You can inspect that on IGV, using SAMPLE.<ALLELE_COMBINATION>.fas as reference |
| SAMPLE.<ALLELE_COMBINATION>.fas | The reference sequence for the detected alleles, which can be used with the BAM file above. |
| | |









> [!TIP]
> Including `--plots` generates visual diagnostic charts invaluable for evaluating ambiguity or novel alleles.

> [!TIP]
> If target genes are not amplified as a single fragment (e.g., when two overlapping fragments cover the gene), try increasing `-downsample` to 200 or higher. While this slows down analysis, it improves accuracy—especially when read depth is unbalanced across fragments.


#### Results Directory
* **Customized outputs:** `/path/to/output_directory/genotype/customized/`
* **CDS outputs:** `/path/to/output_directory/genotype/cds/`

> [!WARNING]
> **Quality Control & Candidate Selection:**
> * **Missing Variants:** Discard calls with high missing variant counts, typically caused by short reads (< 100 bp) or low depth (< 20x for WGS).
> * **Novel Alleles:** Ratios < 1.0 indicate potential novel alleles (the call provided is the closest known candidate).
> * **Unresolved Ambiguities:** Samples labeled `*unresolved` contain too many potential combinations. Inspect individual sample reports and diagnostic plots to identify candidates.
> * **3-field calls:** Always cross-compare outputs between `genotype/cds` and `genotype/customized` folders. It is important for class II genes.

#### Checking the plots
You can inspect the plots to resolve ambiguities, check where new variants occur, or check if reported alleles completely fit the reads.

![plot Example](../images/HLA-A_plot_amplicon.png)  
*Example: Read depth across the selected alleles, for HLA-A*


---

### Step 4: Generate Multi-Sample VCF Files (`hla-mapper snp`) - optional

To consolidate multi-sample variant calls into VCF files, run the variant target mode desired:

```bash
# Variants within CDS
hla-mapper snp -output /path/to/output_directory --cds

# Variants within Exons
hla-mapper snp -output /path/to/output_directory --exons

# Variants within Exons and Introns
hla-mapper snp -output /path/to/output_directory --introns
```

*Alternatively, you can indicate a BED file or a model VCF:*

```bash
# Indicating a BED file
hla-mapper snp -output /path/to/output_directory -bed path_to_bed_file

# Indicating an example VCFe
hla-mapper snp -output /path/to/output_directory -vcf path_to_vcf
```


#### Primary VCF Outputs (`/output_directory/snps/`)
1. `combined.checked.treated.trim.minac.norm.vcf`: Quality-filtered variant calls.
2. `combined.checked.treated.trim.minac.norm.phased.vcf`: Quality-filtered and phased variants (phased using WhatsHap).

> [!TIP]
> You can load and inspect these output VCF files interactively using **IGV (Integrative Genomics Viewer)**.