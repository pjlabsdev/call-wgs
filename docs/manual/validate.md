# call-wgs-validate

```
call-wgs-validate count --ga4gh output.vcf.gz --tool NAME --sample NAME
call-wgs-validate sv-count --tool NAME --group NAME --bench DIR[,DIR]
call-wgs-validate cnv-count --tool NAME --truth VCF --bed BED --calls VCF [--min 5000] [--contigs A,B] [--list]
call-wgs-validate label --calls FEAT.vcf --tp-squash TP.vcf.gz --fp-squash FP.vcf.gz --tp-gt TP.vcf.gz --out TABLE.tsv
call-wgs-validate train --table A.tsv[,B.tsv] --target real|gt --out MODEL.txt
call-wgs-validate score --table A.tsv --model MODEL.txt --target real|gt
```

`count` counts true positives, false negatives and false positives by type from the ga4gh output of
rtg vcfeval, one line per type. `sv-count` adds up the results of truvari bench (`summary.json` of each folder).
`cnv-count` compares large deletions and duplications with a sequence-resolved truth: a call and an
event match when each covers half of the other; `--list` names every one. `label`, `train` and `score` build and check the learned models from
a run with `CALLWGS_FEATURES=1`. Data, truth sets and commands:
[validation/README.md](../../validation/README.md).
