# Changelog

## 0.2.1 (2026-12-08)

- Same code as 0.2.0; release created to archive the software on Zenodo.

## 0.2.0 (2026-12)

- `genotypes.tsv` now starts with `CHROM` and `POS` columns.
- `clonality_metrics.py` counts opposite homozygotes per genomic window (`opp_hom_windows`) and per contig (`opp_hom_contigs`) in addition to per site. New parameter `--window_size` (default 10000 bp).
- Tables without `CHROM`/`POS` (written by 0.1.0) are still accepted; window columns are then `NA`.
- `CLONALITY` has a stub block, so `nextflow run main.nf -profile test -stub` now completes and runs the metrics script on the stub table.
- Corrected documentation: read processing can change the number of opposite-homozygous sites (clustered sites in a few regions), but not the number of windows that contain them. Added guidance on calibrating clone thresholds with independent DNA extractions.

## 0.1.0 (2026-11)

- First release: read chunking, mapping, joint genotyping, pairwise discordance, opposite homozygotes and 2-vs-rest group splits.
