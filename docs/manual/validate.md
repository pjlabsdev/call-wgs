# call-wgs-validate

```
call-wgs-validate count --ga4gh output.vcf.gz --bed BED --tool NAME --sample NAME
call-wgs-validate sv-count --tool NAME --group NAME --bench DIR[,DIR]
call-wgs-validate sv-open --tool NAME --group NAME --truth VCF --bed BED --calls VCF[,VCF]
call-wgs-validate cnv-count --tool NAME --truth VCF --bed BED --calls VCF [--min 5000] [--contigs A,B] [--list]
call-wgs-validate label --calls FEAT.vcf --tp-squash TP.vcf.gz --fp-squash FP.vcf.gz --tp-gt TP.vcf.gz --out TABLE.tsv
call-wgs-validate train --table A.tsv[,B.tsv] --target real|gt --out MODEL.txt
call-wgs-validate merge --models A.txt,B.txt --out MODEL.txt
call-wgs-validate score --table A.tsv --model MODEL.txt --target real|gt
```

`count` counts true positives, false negatives and false positives by type from the ga4gh output of
rtg vcfeval, one line per type. Only records inside `--bed`, the regions given to vcfeval with `-e`, count: vcfeval also
marks calls outside of them as false where the truth has a record with another genotype. `sv-count` adds up the results of truvari bench (`summary.json` of each folder).
`sv-open` counts insertions of which only both ends are known (`<INS>`; truvari skips them) by place: found, false, right genotype.
`cnv-count` compares large deletions and duplications with a sequence-resolved truth: a call and an
event match when each covers half of the other; `--list` names every one. `label`, `train`, `merge` (the mean of several models as one file) and `score` build and check the learned models from
a run with `CALLWGS_FEATURES=1 CALLWGS_MIN_QUAL=5 CALLWGS_MODEL=0 CALLWGS_GT_MODEL=0`; with a genotype model
switched on the labels would describe its output instead of the genotype it has to judge. Data, truth sets and commands:
[validation/README.md](../../validation/README.md).
