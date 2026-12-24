# call-wgs-validate

```
call-wgs-validate count --ga4gh output.vcf.gz --tool NAME --sample NAME
call-wgs-validate label --calls FEAT.vcf --tp-squash TP.vcf.gz --fp-squash FP.vcf.gz --tp-gt TP.vcf.gz --out TABLE.tsv
call-wgs-validate train --table A.tsv[,B.tsv] --target real|gt --out MODEL.txt
call-wgs-validate score --table A.tsv --model MODEL.txt --target real|gt
```

`count` counts true positives, false negatives and false positives by type from the ga4gh output of
rtg vcfeval, one line per type. `label`, `train` and `score` build and check the learned models from
a run with `CALLWGS_FEATURES=1`. Data, truth sets and commands:
[validation/README.md](../../validation/README.md).
