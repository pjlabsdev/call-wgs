# call-wgs

Varianten aus WGS: SNVs, kleine Indels, Strukturvarianten und Kopienzahl in einem Lauf.

Teil von PJ Labs: Jedes externe Werkzeug der Genom-Auswertung wird durch ein eigenes Tool ersetzt, komplett in Rust, schneller und genauer als das Original, gemessen an einer vom Original unabhängigen Wahrheit.

**Ersetzt:** bcftools call, GATK HaplotypeCaller, DeepVariant, Delly, Manta, CNVkit

## Stand

In Entwicklung. Die Verfahren entstehen zuerst in Genome 4 und werden hierher ausgegliedert, sobald sie gegen ihr Original gemessen sind.

## Plan

- SNVs und kleine Indels gegen GIAB v4.2.1 (HG001 bis HG007), Messlatte GATK HaplotypeCaller und DeepVariant
- Strukturvarianten gegen GIAB HG002 SV v0.6 und T2T-Q100, Messlatte Delly und Manta
- Kopienzahl gegen CNVkit, mit derselben Abdeckung aus qc-wgs
- Ziel: genauer als GATK auf GIAB bei weniger Rechenzeit, lokal auf einem Gerät

## Lizenz

MIT. Research use only.
