# call-wgs

SNVs and small indels from whole-genome short reads (BAM or CRAM), in one Rust program without any
external tool at run time. It is built to replace GATK HaplotypeCaller and bcftools call; structural
variants (Delly, Manta) and copy numbers (CNVkit) are in work and not part of this version.
Research use only.

## Accuracy

Errors (missed plus false variants) on chr20 at 35x against GIAB v4.2.1, counted with RTG vcfeval:

| Sample | SNV call-wgs | SNV GATK HC | Indel call-wgs | Indel GATK HC |
|---|---|---|---|---|
| HG003 | 426 | 1117 | 139 | 176 |
| HG004 | 448 | 1192 | 179 | 239 |

GATK HaplotypeCaller 4.6 ran with its defaults, without VQSR or other filters. Settings of call-wgs
were chosen on these two samples and the learned models were trained on HG002, so none of the three
is unseen. Files and commands: [validation](validation/README.md).

A 30x genome takes about 20 minutes and 3 GB of memory on a MacBook with 10 cores (HG002).

## Use

```bash
cargo build --release
call-wgs faidx GRCh38.fa                 # once per reference
call-wgs call --bam sample.bam --ref GRCh38.fa --out out/sample.vcf.gz
open out/sample.html                     # Linux: xdg-open
```

Written: the VCF with Tabix index, the key numbers as JSON, a result page in German and English, the
report part for Genome and a run log. Manual: [docs/manual](docs/manual/README.md).

## Limits

- All chromosomes are called as diploid, also X, Y and M.
- Measured on GRCh38, 30x and 35x Illumina reads of 150 bases, in the GIAB benchmark regions.
- Variants above about 50 bases are found only in part.

## License

MIT. What changed: [CHANGELOG.md](CHANGELOG.md).
