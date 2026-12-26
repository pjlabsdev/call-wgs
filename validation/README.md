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
| Lernen (vorher einmal ungesehen gemessen, Stand 646ed86) | HG001, HG005 | chr20 aus `HG00{1,5}.novaseq.pcr-free.30x.dedup.grch38.bam` unter `https://storage.googleapis.com/brain-genomics-public/research/sequencing/grch38/bam/novaseq/wgs_pcr_free/30x/` | GIAB v4.2.1 (`https://giab.s3.amazonaws.com/release/`) |
| Ungesehen, einmal gemessen (24.12.2026) | HG006, HG007 | chr14, gleicher Ort | GIAB v4.2.1 |

Referenz: `GCA_000001405.15_GRCh38_no_alt_analysis_set.fa` (gleicher Ort).

## Vergleich

- GATK HaplotypeCaller 4.6 (Vorgaben), bcftools mpileup/call 1.21 (`-a AD,DP`, `call -mv`)
- Auswertung: RTG vcfeval (ga4gh-Ausgabe), gezählt wie hap.py je SNV und Indel

## Ergebnisse

`results/chr20_v421.tsv`: HG003 und HG004, chr20, an denen Einstellungen und Modelle ausgewählt wurden.
`results/chr11_v421.tsv`: HG006 und HG007 (30x, gleicher Ort), chr11, einmal gemessen mit dem Stand f80a75c. chr11 diente
bei keiner Probe zum Lernen oder Einstellen von SNV und Indel. `call-wgs-sure`: ohne die Zeilen mit `UNSURE`. GATK rechnete in
18 Teilen ohne chr11:50500000-54600000 (Zentromer), dort liegt keine Wahrheit. Damit ist chr11 verbraucht.
`results/chr12_v421.tsv`: HG006 und HG007 (30x, gleicher Ort), chr12, einmal gemessen mit dem Stand 24e1129. chr12 dieser
Proben diente nicht zum Lernen oder Einstellen. Von HG002 war chr12 im ganzen Genom enthalten, dessen falsche Aufrufe
die Regeln GQ, SHARE und DEPTH für `UNSURE` ergaben. GATK rechnete in 18 Teilen ohne chr12:34300000-37700000
(Zentromer), dort liegt keine Wahrheit. Damit ist chr12 verbraucht.
`results/chr14_v421.tsv`: HG006 und HG007, chr14, nach dem Festlegen einmal gemessen. Weder diese Proben noch
chr14 dienten zum Lernen oder Einstellen von SNV und Indel. Die beiden sind die Eltern von HG005, von dem nur chr20
zum Lernen diente. `call-wgs-646ed86` ist der Stand davor (Modelle v2, Reads ab Mapping-Qualität 20).
`results/chr20_v421_646ed86.tsv`: HG001 und HG005, chr20, einmal ungesehen mit dem Stand 646ed86 gemessen; seither Lerndaten.
Vergleich immer mit GATK HaplotypeCaller 4.6 (außer HG003 und HG004 in Teilen gerechnet). Je Probe und Programm:

```bash
call-wgs call --bam HG003...chr20.bam --ref GRCh38_no_alt.fa --out q.vcf.gz --region chr20
rtg vcfeval -b HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -c q.vcf.gz -t chr20.sdf \
    -e chr20.bed -o ev --output-mode=ga4gh       # chr20.bed: chr20 aus ..._noinconsistent.bed
call-wgs-validate count --ga4gh ev/output.vcf.gz --bed chr20.bed --tool call-wgs --sample HG003
```

Bis zum 24.12.2026 zählte `count` auch Aufrufe außerhalb der BED als falsch, bei beiden Programmen. Alle Tabellen mit
`_v421` sind seither aus denselben vcfeval-Ausgaben neu gezählt; ältere Zahlen im CHANGELOG enthalten den Fehler.

`results/depth_unsure_v421.tsv`: alle Aufrufe (`all`) und nur die ohne `UNSURE` (`sure`), bei voller Tiefe, mit 70 % und
50 % der Reads (`samtools view --subsample 0.7 --subsample-seed 7`, `--subsample 0.5`) und auf chr14 bei 30x. HG003 und
HG004 sind Prüfproben, an chr20 und chr14 wurden die Regeln für `DOUBT` gewählt, chr14 von HG006 und HG007 war schon einmal gemessen: keine ungesehenen Zahlen.
Für `sure` werden die Zeilen mit `UNSURE` vor vcfeval entfernt; was dann fehlt, zählt als FN.

`results/sex_hg002.tsv`: X und Y von HG002 (35x) außerhalb der pseudoautosomalen Regionen gegen Q100 v1.1, mit und ohne
`CALLWGS_COPIES`. Zeilen der Wahrheit mit `*` weggelassen, vcfeval mit `--squash-ploidy` (der Genotyp zählt nicht).
Die BAM enthielt X, Y, M und chr20 (für die Tiefe der Autosomen).

### Gelernte Modelle (SNV und Indel)

`models/real_v3.txt` (Variante echt oder falsch) und `models/gt_v3.txt` (Genotyp richtig oder falsch) sind je das Mittel
aus zwei Modellen: A aus HG002 chr17 bis chr22 (300 Bäume), B aus HG002 chr15 bis chr22 mit chr20 von HG001 und HG005
(600 Bäume). Je Chromosom:

```bash
CALLWGS_FEATURES=1 CALLWGS_MIN_QUAL=5 CALLWGS_MODEL=0 CALLWGS_GT_MODEL=0 call-wgs call ... --out f.vcf
rtg vcfeval ... --all-records --squash-ploidy -o sq ; rtg vcfeval ... --all-records -o gt
call-wgs-validate label --calls f.vcf.gz --tp-squash sq/tp.vcf.gz --fp-squash sq/fp.vcf.gz --tp-gt gt/tp.vcf.gz --out t17.tsv
call-wgs-validate train --table t17.tsv,t18.tsv,... --target real --out A_real.txt      # B: --trees 600
call-wgs-validate merge --models A_real.txt,B_real.txt --out models/real_v3.txt
```

`models/real_v3_low.txt` und `models/gt_v3_low.txt` (geringe Tiefe) entstehen ebenso, je 300 Bäume, mit zusätzlichen
Tabellen aus HG002 chr17 bis chr22 mit halbierten Reads in beiden Teilmodellen.

### Strukturvarianten

`results/sv_hg002.tsv`: HG002 (35x, gleicher Ort wie oben, Ausschnitte je Chromosom), Gruppe `check` =
chr15, 16, 21, 22, an denen Änderungen geprüft wurden, Gruppe `unseen` = chr12, 13, 14, nach dem Festlegen
aller Einstellungen einmal gemessen (Stand 24e1129), Gruppe `chr12-14` = dieselben ein zweites Mal, mit `CALLWGS_SV_BOTH`,
also nicht mehr ungesehen. Trainiert wurde auf chr17 bis chr20. Wahrheit:
`GRCh38_HG002-T2TQ100-V0.9_stvar.vcf.gz` und `.benchmark.bed` (Genome in a Bottle), Varianten ab 50 Basen.
Vergleich: Manta 1.6.0 und Delly 2.8.5 (`delly sr`), jeweils mit Vorgaben, nur PASS. Alle drei bekommen
dieselben Reads: das Chromosom und die Partner-Reads, die auf anderen Chromosomen liegen.

```bash
call-wgs sv --bam HG002.chr21.bam --ref GRCh38_no_alt.fa --out q.vcf.gz --region chr21
truvari bench -b truth_21.vcf.gz -c q.vcf.gz -o ev21 --includebed bed_21.bed --passonly -N \
    --pick ac -d -f GRCh38_no_alt.fa                     # truvari 5.5.0
call-wgs-validate sv-count --tool call-wgs --group check --bench ev15,ev16,ev21,ev22
```

`results/sv_open_hg002.tsv`: Insertionen, von denen nur beide Enden bekannt sind (`<INS>`). truvari übergeht sie, auch die
von Manta. Gezählt nach dem Ort: höchstens 50 Basen neben einer Insertion der Wahrheit ab 100 Basen.

```bash
call-wgs-validate sv-open --tool call-wgs --group check --truth GRCh38_HG002-T2TQ100-V0.9_stvar.vcf.gz \
    --bed GRCh38_HG002-T2TQ100-V0.9_stvar.benchmark.bed --calls q15.vcf,q16.vcf,q21.vcf,q22.vcf
```

Lernen: Für die Modelle v3 galt ein `<INS>` nach derselben Regel als echt; die übrigen Zeilen nach truvari (`--pick multi`),
echtes 1/1 auch dann, wenn die Wahrheit zwei heterozygote Einträge auf beiden Haplotypen hat. 250 Bäume für echt oder falsch,
150 der Tiefe 4 für den Genotyp.

`results/sv_unsure_hg002.tsv`: alle Funde (`all`) und nur die ohne `UNSURE` (`sure`); `results/cnv_unsure_hg002.tsv`
dasselbe für Kopienzahlen am ganzen Genom. Die Grenze 0,965 (Stand 24e1129: 0,95) wurde an chr15, 16, 21, 22 gewählt und an chr12 bis 14
nachgeprüft (dort war vorher schon einmal gemessen worden), die Grenze 150 der Kopienzahlen am ganzen Genom derselben Probe.
Die Zeilen mit `UNSURE` werden vor der Auswertung entfernt; was dann fehlt, zählt als übersehen.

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
