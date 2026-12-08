# yeast-clonality

Nextflow pipeline to assess clonality and strain relatedness in heterozygous diploid yeasts from Oxford Nanopore data.

## Why

In highly heterozygous yeasts (e.g. *Metschnikowia pulcherrima*, ~3% heterozygosity), common shortcuts mislead:

- **Assembly ANI has no fixed meaning for clonal identity.** Each assembly picks haplotypes arbitrarily along the genome, so two assemblies of the *same* clone can differ by ~1.5% in a species with ~3% heterozygosity, while distinct lineages of a less heterozygous species can look identical.
- **Read length creates false genotype differences.** Samples with longer reads resolve heterozygous sites that short-read samples call homozygous, producing spurious "sub-groups".

This pipeline compares **genotypes**, not assemblies: all samples are genotyped jointly on one common reference after normalizing read length, and pairs are scored by **opposite homozygotes** (0/0 vs 1/1), which haplotype mosaicism cannot create. Opposite homozygotes are reported per site and per genomic window (default 10 kb). Use the window count to compare isolates: sites cluster in loss-of-heterozygosity tracts and in regions that map differently with long and short reads, so the site count can change with read processing while the window count stays stable.

## Steps

| Step | What it does |
| --- | --- |
| `CHUNK_READS` | Splits reads into fixed-length pieces (`--chunk_size`, default 2 kb) |
| `MAP_READS` | Maps every sample to the common reference (minimap2) |
| `MAKE_REGIONS` | Keeps contigs ≥ `--min_contig_len` and splits them into `--call_chunks` groups |
| `JOINT_CALL` | Joint genotyping of all samples per region group (bcftools, ONT sup preset) |
| `MERGE_CALLS` | Concatenates per-region VCFs and writes a genotype table |
| `CLONALITY` | Pairwise discordance, opposite homozygotes per site and per window and, for `--group`, 2-vs-rest splits |

## Requirements

Nextflow ≥ 23.04 and, on the path of each task: `minimap2`, `samtools`, `bcftools ≥ 1.20`, `seqkit`, `python3` (see `environment.yml`).

## Quick start

1. Make a samplesheet (see `assets/samplesheet_example.csv`):

   ```csv
   sample,fastq_dir
   Lev_1,/path/to/fastq_pass/barcode01
   Lev_2,/path/to/fastq_pass/barcode02
   ```

   Each `fastq_dir` must contain that sample's `*.fastq.gz` files.

2. Run on a SLURM cluster using an existing micromamba environment:

   ```bash
   nextflow run main.nf -profile leftraru \
       --samplesheet samplesheet.csv \
       --reference   Lev_6.fa \
       --group       'Lev_1,Lev_2,Lev_3,Lev_4,Lev_5' \
       --conda_env   ani \
       --outdir      results
   ```

3. Structural test (no tools needed, seconds):

   ```bash
   nextflow run main.nf -profile test -stub
   ```

## Outputs

```
results/
├── variants/   joint.vcf.gz, genotypes.tsv
├── clonality/  pairwise.tsv, group_splits.tsv, summary.txt
└── pipeline_info/  report.html, timeline.html
```

**Reading `pairwise.tsv`:** columns are `comparable_sites`, `discordant`, `discordance_pct`, `opposite_homozygotes` (sites), `opp_hom_windows` (windows of `--window_size` bp with at least one opposite homozygote) and `opp_hom_contigs`. `genotypes.tsv` starts with `CHROM` and `POS` columns. Clonal isolates show 0-1 opposite homozygotes and discordance at the noise level; distinct lineages show tens to thousands.

**Calibrating what counts as a clone.** Read halves of one sample only measure sampling noise: they share the DNA extract, library and barcode. Differences between independently prepared samples can add spurious opposite homozygotes, especially with older chemistries (R9.4.1). Before calling two isolates distinct on a few windows, sequence one isolate from two independent DNA extractions, or check a subset with short reads. A conclusion that isolates are clonal is conservative; small differences need confirmation.

**Reading `group_splits.tsv`:** a real sub-lineage appears as one split well above the others; if all splits are similar, there is no sub-structure.

## Choosing the reference

Use the assembly of a sample with good coverage that is **not** unusually fragmented or haplotype-duplicated. Results should not depend on this choice; rerunning with a second reference is a useful check.

## Parameters added in 0.2.0

`--window_size` (default 10000): window length in bp for counting opposite homozygotes per region.

## Status

Version 0.2.1. Tested on *Metschnikowia pulcherrima* (R10.4.1) and the diploid wine 3 subpopulation of *Brettanomyces bruxellensis* (R9.4.1, validated against Illumina genotypes). Genotypes are called under a diploid model; polyploid strains need a ploidy-aware caller. Planned: rDNA variant quantification, mitochondrial comparison, read simulation for benchmarking, containers. See `CHANGELOG.md`.

## Citation

If you use yeast-clonality, please cite the release you used (DOI in `CITATION.cff` and on Zenodo).
