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
| Ungesehen, einmal gemessen (Stand 646ed86, 24.12.2026) | HG001, HG005 | chr20 aus `HG00{1,5}.novaseq.pcr-free.30x.dedup.grch38.bam` unter `https://storage.googleapis.com/brain-genomics-public/research/sequencing/grch38/bam/novaseq/wgs_pcr_free/30x/` | GIAB v4.2.1 (`https://giab.s3.amazonaws.com/release/`) |
| Noch ungesehen | HG006, HG007 | gleicher Ort | GIAB v4.2.1 |

Referenz: `GCA_000001405.15_GRCh38_no_alt_analysis_set.fa` (gleicher Ort).

## Vergleich

- GATK HaplotypeCaller 4.6 (Vorgaben), bcftools mpileup/call 1.21 (`-a AD,DP`, `call -mv`)
- Auswertung: RTG vcfeval (ga4gh-Ausgabe), gezählt wie hap.py je SNV und Indel

## Ergebnisse

`results/chr20_v421.tsv`: HG001, HG003, HG004 und HG005, chr20, gegen GIAB v4.2.1, call-wgs mit seinen Vorgaben und
GATK HaplotypeCaller 4.6 (HG001 und HG005 in vier Teilen zu 16 Mb gerechnet). Je Probe und Programm:

```bash
call-wgs call --bam HG003...chr20.bam --ref GRCh38_no_alt.fa --out q.vcf.gz --region chr20
rtg vcfeval -b HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c q.vcf.gz -t chr20.sdf \
    -e chr20.bed -o ev --output-mode=ga4gh       # chr20.bed: chr20 aus ..._noinconsistent.bed
call-wgs-validate count --ga4gh ev/output.vcf.gz --tool call-wgs --sample HG003
```

### Strukturvarianten

`results/sv_hg002.tsv`: HG002 (35x, gleicher Ort wie oben, Ausschnitte je Chromosom), Gruppe `check` =
chr15, 16, 21, 22, an denen Änderungen geprüft wurden, Gruppe `unseen` = chr12, 13, 14, nach dem Festlegen
aller Einstellungen einmal gemessen. Trainiert wurde auf chr17 bis chr20. Wahrheit:
`GRCh38_HG002-T2TQ100-V0.9_stvar.vcf.gz` und `.benchmark.bed` (Genome in a Bottle), Varianten ab 50 Basen.
Vergleich: Manta 1.6.0 und Delly 2.8.5 (`delly sr`), jeweils mit Vorgaben, nur PASS. Alle drei bekommen
dieselben Reads: das Chromosom und die Partner-Reads, die auf anderen Chromosomen liegen.

```bash
call-wgs sv --bam HG002.chr21.bam --ref GRCh38_no_alt.fa --out q.vcf.gz --region chr21
truvari bench -b truth_21.vcf.gz -c q.vcf.gz -o ev21 --includebed bed_21.bed --passonly -N \
    --pick ac -d -f GRCh38_no_alt.fa                     # truvari 5.5.0
call-wgs-validate sv-count --tool call-wgs --group check --bench ev15,ev16,ev21,ev22
```

### Kopienzahlen

`results/cnv_hg002.tsv`: HG002, dieselbe Wahrheit, Ereignisse ab 5 000 Basen. Schwellen gewählt an chr1
bis chr3, die für Duplikationen (`CNV_REPEAT_QUAL`, `CNV_JOIN`) am ganzen Genom. `chr15-22`: Vergleich mit CNVkit 0.9.14 (`batch -n -m wgs`, Vorgaben) auf den acht
zusammengefügten Ausschnitten. `genome`: ganzes Genom aus `HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.bam`,
als Zähldatei (Contig, Fenster zu 100 Basen, Reads mit Mapping-Qualität ab 20, darunter) gelesen.

```bash
call-wgs cnv --bam HG002.bam --ref GRCh38_no_alt.fa --out q.vcf
call-wgs-validate cnv-count --tool call-wgs --truth GRCh38_HG002-T2TQ100-V0.9_stvar.vcf.gz \
    --bed GRCh38_HG002-T2TQ100-V0.9_stvar.benchmark.bed --calls q.vcf --contigs chr15,chr16,...
```
