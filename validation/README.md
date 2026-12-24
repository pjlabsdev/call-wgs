# Validierung

Hier entstehen Datenlisten, Quellen der Wahrheit und die Befehle, mit denen
jede Zahl aus Paper, Release und PR nachgerechnet werden kann
(`call-wgs-validate`, siehe [Handbuch](../docs/manual/validate.md)). Die Wahrheit ist unabhängig vom ersetzten Original.

## Daten (Stufe 1, SNV und Indel)

Alle Dateien liegen öffentlich unter
`https://storage.googleapis.com/deepvariant/case-study-testdata/`.

| Zweck | Probe | Reads | Wahrheit |
|---|---|---|---|
| Entwicklung | HG002 | `HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.chr20.bam` | GIAB v4.2.1 (`HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`, `..._noinconsistent.bed`), T2T-Q100 v1.1 (`GRCh38_HG2-T2TQ100-V1.1_smvar.vcf.gz`, `.benchmark.bed`) |
| Prüfung | HG003, HG004 | `HG00{3,4}.novaseq.pcr-free.35x.dedup.grch38_no_alt.chr20.bam` | GIAB v4.2.1 |
| Ungesehen (erst für eingefrorene Versionen) | HG002 bis HG004, andere Chromosomen; HG005 bis HG007 | ganze BAMs | GIAB v4.2.1 / v3.3.2 |

Referenz: `GCA_000001405.15_GRCh38_no_alt_analysis_set.fa` (gleicher Ort).

## Vergleich

- GATK HaplotypeCaller 4.6 (Vorgaben), bcftools mpileup/call 1.21 (`-a AD,DP`, `call -mv`)
- Auswertung: RTG vcfeval (ga4gh-Ausgabe), gezählt wie hap.py je SNV und Indel

## Ergebnisse

`results/chr20_v421.tsv`: HG003 und HG004, chr20, gegen GIAB v4.2.1, call-wgs mit seinen Vorgaben und
GATK HaplotypeCaller 4.6. Je Probe und Programm:

```bash
call-wgs call --bam HG003...chr20.bam --ref GRCh38_no_alt.fa --out q.vcf.gz --region chr20
rtg vcfeval -b HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c q.vcf.gz -t chr20.sdf \
    -e chr20.bed -o ev --output-mode=ga4gh       # chr20.bed: chr20 aus ..._noinconsistent.bed
call-wgs-validate count --ga4gh ev/output.vcf.gz --tool call-wgs --sample HG003
```
