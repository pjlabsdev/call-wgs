# call-wgs

SNVs, small indels, structural variants and copy numbers from whole-genome short reads (BAM or CRAM),
in one Rust program without any external tool at run time. It is built to replace GATK
HaplotypeCaller and bcftools call (`call-wgs call`), Manta and Delly (`sv`) and CNVkit (`cnv`).
Research use only.

## Accuracy

### SNVs and small indels

Errors (missed plus false variants) against GIAB v4.2.1, counted with RTG vcfeval:

| Sample | SNV call-wgs | SNV GATK HC | Indel call-wgs | Indel GATK HC |
|---|---|---|---|---|
| HG006 | 2313 | 3995 | 738 | 930 |
| HG007 | 1741 | 3004 | 590 | 743 |
| HG003 | 357 | 1109 | 73 | 135 |
| HG004 | 367 | 1183 | 103 | 199 |

HG006 and HG007 (30x, chr12) are unseen: chr12 of these samples served neither for training nor for settings, and it
was measured once. Most of the remaining errors are missed variants, many at places with few reads. Settings of call-wgs
were chosen on HG003 and HG004 (35x, chr20), so these two look better than new data will. The learned models were
trained on HG002 (chr15 to chr22) and on chr20 of HG001 and HG005; the rules for unsure calls were chosen on chr20,
on chr14 of HG006 and HG007 and on the false calls of a whole genome of HG002. GATK HaplotypeCaller 4.6 ran with its
defaults, without VQSR or other filters.
Files and commands: [validation](validation/README.md).

Calls that are not certain carry the flag `UNSURE`, about 10 % of the SNVs and 28 % of the indels. Among the
others, false ones on the unseen chromosome (HG006 and HG007 together):

| Kind | False without `UNSURE` | False among all |
|---|---|---|
| SNV | 16 of 299184 | 951 of 314170 |
| Indel | 6 of 38652 | 334 of 42587 |

A 30x genome takes about 20 minutes and 3 GB of memory on a MacBook with 10 cores (HG002).

### Structural variants

HG002 at 35x, chr12, 13 and 14, variants of 50 bases or more against the T2T-Q100 truth v0.9,
compared with truvari (sequence similarity of 70 % or more):

| Program | Real ones found | False | Missed |
|---|---|---|---|
| call-wgs | 1102 | 174 | 2087 |
| Manta 1.6 | 710 | 131 | 2479 |
| Delly 2.8 | 359 | 124 | 2830 |

Of long insertions often only the two ends are known. truvari skips these records; by place, call-wgs
finds another 100 real ones and 4 false ones, Manta 78 and 4.

All three had the same reads: those of the chromosome and their mates on other chromosomes.
The genotype was right in 86 % of the calls (Manta 85 %, Delly 94 %); truvari counts one insertion on both
haplotypes as wrong when the two copies differ in a base. No model was trained on these chromosomes, but
they are not unseen any more: this is their second measurement (the first: 999, 196, 2190). Most of the truth lies in tandem repeats or is longer than a read, where short reads show little. The
models were trained on other chromosomes of the same sample; an unseen sample is not measured yet.

### Copy numbers

HG002 at 35x, chr15 to chr22, 5,000 bases or more, against the same truth. A call counts as found
when call and truth each cover half of the other:

| Program | Kind | Found | False | Missed |
|---|---|---|---|---|
| call-wgs | deletion | 16 | 1 | 16 |
| CNVkit 0.9.14 | deletion | 5 | 11 | 27 |
| call-wgs | duplication | 6 | 13 | 14 |
| CNVkit 0.9.14 | duplication | 5 | 11 | 15 |

On these eight chromosomes call-wgs took 27 s and CNVkit 148 s with 4 threads. For
duplications the two are about equal, and both weak. In the whole genome call-wgs found 119 of 221
deletions with 7 false ones, and 14 of 48 duplications with 31 false ones. The settings were chosen on
chr1 to chr3 of the same sample, those for duplications on the whole genome; an unseen sample is not
measured yet.

## Use

```bash
cargo build --release
call-wgs faidx GRCh38.fa                 # once per reference
call-wgs call --bam sample.bam --ref GRCh38.fa --out out/sample.vcf.gz
call-wgs sv   --bam sample.bam --ref GRCh38.fa --out out/sample.sv.vcf.gz
call-wgs cnv  --bam sample.bam --ref GRCh38.fa --out out/sample.cnv.vcf.gz
open out/sample.html                     # Linux: xdg-open
```

Written: the VCF with Tabix index, the key numbers as JSON, a result page in German and English, the
report part for Genome and a run log. Manual: [docs/manual](docs/manual/README.md).

## Limits

- All chromosomes are called as diploid, also X, Y and M.
- Measured on GRCh38, 30x and 35x Illumina reads of 150 bases, in the GIAB benchmark regions.
- Structural variants and copy numbers in repeats are found only in part.

## License

MIT. What changed: [CHANGELOG.md](CHANGELOG.md).
