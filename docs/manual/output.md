# Output

## PREFIX.vcf.gz

VCF 4.2, one sample, sorted, with Tabix index. FILTER is `PASS`, or the reasons a record was
rejected: `ML` (learned model), `QD` (quality per read with the variant below 2), `FS` (strand
bias), `Strand` (an indel that only reads of one strand show while many of the other do not; not genotyped: GT 0/1, GQ 0,
QUAL 0). INFO: `FS`, `SOR`, and two probabilities of the learned models: `PV`, the variant is real, and `PG`, the
genotype is right. A record with less than 0.995 in either carries the flag `UNSURE`, and so does one with
`DOUBT`, where the reads themselves speak against the genotype: `SHARE` (fewer reads carry one of the alleles than fits a
heterozygous genotype, as in a mutation of only some cells), `FEW` (homozygous, but too few reads to rule out a second
allele), `LENGTH` (many reads show another length of the indel), `NEAR` (next to an unsure indel), `OVERLAP` (an SNV under
a possible deletion was called there), `GQ` (the reads
alone give a genotype quality below 20), `DEPTH` (far more reads than elsewhere, as from two copies of a sequence), `MISFIT` (many reads show differences nearby that no call explains), `COPIES` (two alleles on X or Y of a man or on
chrM, or a call on Y in a woman). It stays `PASS`: most such
calls are right, but most wrong calls are among them. FORMAT: `GT:AD:DP:GQ`. All chromosomes are called as diploid, also X, Y
and M.

## PREFIX.lowdepth.bed.gz

Places where a missing record does **not** mean that there is no variant: fewer than 10 usable reads (mapping quality 5
or more, no duplicates; `CALLWGS_LOW_DEPTH`), half of that where the sample has one copy (X and Y of a man, chrM), and no
entries on Y of a woman. BED with Tabix index: contig, start (0-based), end, fewest reads in the stretch. N in the
reference is left out. At 30x (HG006, chr14, GIAB regions) these are 4 % of the bases with 64 % of the SNV errors: 21 %
of the SNVs there were missed or got a wrong genotype, 0.5 % everywhere else.

## PREFIX.json

Schema `genome.call.v1`. Variants count when FILTER is PASS.

| Field | Meaning |
|---|---|
| `schema`, `tool`, `version`, `commit` | the program |
| `sample`, `input`, `reference` (`name`, `build`), `regions`, `vcf` | what was called; `regions` is `"all chromosomes"` or a list. `build`: GRCh38, GRCh37, T2T-CHM13v2.0 or unknown, by the length of chromosome 1 |
| `records`, `pass`, `filtered`, `filters` | records written, passed, rejected, and rejected by filter name |
| `snv`, `indel`, `insertion`, `deletion`, `other` | `n`, `het`, `hom`. `indel` holds every site with a length change; `other` the sites with two alleles of different kind and substitutions of several bases. `snv` + `insertion` + `deletion` + `other` = `pass` |
| `unsure` | passed records with the flag `UNSURE`: `snv`, `indel` (everything else) |
| `low_depth` | places with too few reads: `below` (the limit), `bases`, `percent` (of the bases without N), `bed` (the file above); null when switched off |
| `multiallelic` | sites with two different variants |
| `ts`, `tv`, `ts_tv`, `het_hom`, `indel_het_hom` | transitions, transversions, ratios (null without a denominator) |
| `depth` | mean depth of the autosomes, without duplicates, mapping quality 30 or more |
| `sex` | `call`: `XX`, `XY`, `unclear`, or `not_determined` when less than 5 Mb of autosomes, X or Y were called; `x_ratio`, `y_ratio`: depth against the autosomes outside the pseudoautosomal regions |
| `contigs` | per chromosome: `bases`, `callable` (not N), `depth`, `reads`, `snv`, `indel`, `het`, `hom` |
| `indel_lengths` | pairs of length (negative: deletion) and number; ±50 holds the longer ones too |
| `het_snv_allele_fraction`, `genotype_quality` | histograms: `bin` and `counts` |
