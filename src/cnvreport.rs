//! The report part of `call-wgs cnv` (schema `genome.report.v1`), from PREFIX.json with the schema
//! `genome.cnv.v1`. Same structure as the part of `call-wgs call` (report.rs).
use crate::report::{REPO, thousands};
use serde_json::{Value, json};

/// deletions and duplications of 5,000 bases or more in HG002 against the Q100 truth
/// (validation/results/cnv_hg002.tsv, a test compares): tool, kind, found, false, missed
pub const VALIDATION: [(&str, &str, u64, u64, u64); 4] = [("call-wgs", "deletion", 16, 1, 16), ("call-wgs", "duplication", 6, 13, 14), ("cnvkit", "deletion", 5, 11, 27), ("cnvkit", "duplication", 5, 11, 15)];

/// (key, German, English); keys of report.rs that start with "sec-" are shared
pub const MSG: &[(&str, &str, &str)] = &[
    ("title", "Kopienzahlen aus der Lesetiefe", "Copy numbers from the read depth"),
    ("ruo", "Nur für Forschung (RUO). Kein Medizinprodukt. Diese Seite zeigt Bereiche mit abweichender Kopienzahl; was ein einzelner bedeutet, sagt erst die Annotation, und jede medizinische Entscheidung braucht ärztliche Beratung und ein zweites Verfahren.", "Research use only (RUO). Not a medical device. This page shows regions with a different copy number; what a single one means needs annotation, and every medical decision needs professional advice and a second method."),
    ("f-variants", "{ $del } Deletionen ({ $delb } Basen) und { $dup } Duplikationen ({ $dupb } Basen) ab 2 000 Basen ({ $filtered } weitere Abschnitte verworfen, mit Grund in der VCF)", "{ $del } deletions ({ $delb } bases) and { $dup } duplications ({ $dupb } bases) of 2,000 bases or more ({ $filtered } more segments rejected, with the reason in the VCF)"),
    ("f-dup", "Die Duplikationen sind unsicher: An der Vergleichsprobe HG002 waren zwei von drei gemeldeten nicht bestätigt", "The duplications are uncertain: in the reference sample HG002 two of three reported ones were not confirmed"),
    ("f-unsure", "Unsichere Deletionen (Kennzeichen UNSURE in der VCF): { $n } von { $all }, meist kürzer als 5 000 Basen", "Unsure deletions (flag UNSURE in the VCF): { $n } of { $all }, most of them shorter than 5,000 bases"),
    ("f-absent", "Ohne Reads in dieser Datei, deshalb ohne Aussage: { $contigs }", "Without reads in this file, therefore without a statement: { $contigs }"),
    ("f-sex", "Kopien der Geschlechtschromosomen: X { $x }, Y { $y }", "Copies of the sex chromosomes: X { $x }, Y { $y }"),
    ("f-large", "Größter sicherer Bereich mit abweichender Kopienzahl: { $contig }, { $len } Basen, Kopienzahl { $copies }", "Largest sure region with a different copy number: { $contig }, { $len } bases, copy number { $copies }"),
    ("t-longest", "Die längsten Bereiche, sichere zuerst", "The longest regions, sure ones first"),
    ("t-contigs", "Bereiche je Chromosom", "Regions per chromosome"),
    ("c-profile", "Kopien entlang des Genoms", "Copies along the genome"),
    ("ax-pos", "Position (je Punkt 1 Mb)", "position (1 Mb per point)"),
    ("ax-copies", "Kopien", "copies"),
    ("col-contig", "Chromosom", "Chromosome"),
    ("col-start", "Beginn", "Start"),
    ("col-end", "Ende", "End"),
    ("col-kind", "Art", "Kind"),
    ("col-length", "Länge", "Length"),
    ("col-copies", "Kopien", "Copies"),
    ("col-normal", "üblich", "Normal"),
    ("col-sure", "Sicherheit", "Certainty"),
    ("k-sure", "sicher", "sure"),
    ("k-unsure", "unsicher", "unsure"),
    ("col-measured", "gemessen", "Measured"),
    ("k-deletion", "Deletion", "Deletion"),
    ("k-duplication", "Duplikation", "Duplication"),
    ("q-reads", "Reads je 500 Basen", "Reads per 500 bases"),
    ("q-reads-req", "ab 60 (etwa 20x bei 150 Basen je Read); geprüft wurde mit etwa 117", "60 or more (about 20x with reads of 150 bases); validated with about 117"),
    ("q-noise", "Streuung benachbarter Abschnitte", "Spread of neighbouring bins"),
    ("q-noise-req", "höchstens 0,20; darüber werden kleine Bereiche unsicher", "0.20 at most; above, small regions become unsure"),
    ("q-empty", "Abschnitte ohne Reads (Prozent)", "Bins without reads (percent)"),
    ("q-empty-req", "höchstens 5; darüber enthält die Datei nur einen Teil des Genoms (Ausschnitt, Exom, Panel)", "5 at most; above, the file holds only a part of the genome (extract, exome, panel)"),
    ("m-count", "Jeder Mensch trägt Bereiche mit anderer Kopienzahl, die meisten in Wiederholungen und ohne bekannte Wirkung. Die Zahl selbst ist kein Befund.", "Everybody carries regions with a different copy number, most of them in repeats and without a known effect. The number itself is not a finding."),
    ("m-confirm", "Ein Bereich, der für eine Frage wichtig ist, sollte mit einem zweiten Verfahren bestätigt werden (Array, MLPA, qPCR oder lange Reads).", "A region that matters for a question should be confirmed with a second method (array, MLPA, qPCR or long reads)."),
    ("method-text", "Gezählt wird, wie viele Reads in Abschnitten von 500 Basen beginnen. Die Zählung wird um den Einfluss des GC-Gehalts bereinigt und mit den Autosomen verglichen. Ein Hidden-Markov-Modell mit den Kopienzahlen 0 bis 6 teilt jedes Chromosom in Bereiche, deren Enden auf 100 Basen verfeinert werden. Abschnitte mit unbekannten Basen zählen nicht, solche mit vielen uneindeutigen Reads nur für Duplikationen.", "Counted is how many reads start in bins of 500 bases. The count is corrected for the GC content and compared with the autosomes. A hidden Markov model with the copy numbers 0 to 6 splits every chromosome into regions, whose ends are refined to 100 bases. Bins with unknown bases do not count, those with many ambiguous reads only for duplications."),
    ("method-paper", "Programm und Messungen: { $link }", "Program and measurements: { $link }"),
    ("val", "{ $tool }, { $kind } ab 5 000 Basen: { $tp } echte gefunden, { $fp } nicht in der Wahrheit, { $fn } übersehen (HG002, 35x, chr15 bis chr22, gegen die Q100-Wahrheit v0.9)", "{ $tool }, { $kind } of 5,000 bases or more: { $tp } real ones found, { $fp } not in the truth, { $fn } missed (HG002, 35x, chr15 to chr22, against the Q100 truth v0.9)"),
    ("val-note", "Die Schwellen wurden an chr1 bis chr3 derselben Probe gewählt, die für Duplikationen am ganzen Genom. Eine Messung an einer ungesehenen Probe steht aus.", "The thresholds were chosen on chr1 to chr3 of the same sample, those for duplications on the whole genome. A measurement on an unseen sample is outstanding."),
    ("limit-repeats", "In segmentalen Duplikationen verteilen sich die Reads auf mehrere Kopien; Änderungen dort werden oft nicht gefunden oder an der falschen Kopie angezeigt.", "In segmental duplications the reads spread over several copies; changes there are often missed or shown at the wrong copy."),
    ("limit-dup", "Duplikationen werden mit dieser Methode nur zum kleinen Teil gefunden, und die meisten angezeigten stehen nicht in der Wahrheit. Steht die zusätzliche Kopie an einem anderen Ort im Genom, zeigt call-wgs die Stelle des Originals.", "Only a small part of the duplications is found with this method, and most of those shown are not in the truth. When the additional copy lies elsewhere in the genome, call-wgs shows the place of the original."),
    ("limit-ends", "Die Enden sind auf etwa 100 bis 500 Basen genau. Die genauen Bruchpunkte zeigt call-wgs sv, wo Reads sie überspannen.", "The ends are accurate to about 100 to 500 bases. call-wgs sv shows the exact breakpoints where reads cross them."),
    ("limit-mosaic", "Veränderungen in nur einem Teil der Zellen (Mosaik, Tumor) werden nicht gesucht.", "Changes in only a part of the cells (mosaic, tumour) are not looked for."),
    ("limit-low-depth", "Es gibt weniger Reads, mehr Streuung oder mehr Abschnitte ohne Reads als im geprüften Bereich; kleine Bereiche können fehlen oder falsch sein.", "There are fewer reads, more spread or more bins without reads than in the validated range; small regions may be missing or wrong."),
];

const MIN_READS: f64 = 60.0;
const MAX_NOISE: f64 = 0.2;
const MAX_EMPTY: f64 = 0.05;
pub const KINDS: [&str; 2] = ["deletion", "duplication"];

/// findings, results, quality and the other fields that differ from the part of `call`
pub fn fields(rep: &Value, file: &str) -> Vec<(&'static str, Value)> {
    let tx = |key: &str, args: Value| json!({"key": key, "args": args});
    let k = |key: &str| json!({"key": key});
    let num = |v: &Value| thousands(v.as_u64().unwrap_or(0));
    let src = |p: &str| json!({"file": file, "path": p});
    let empty = vec![];
    let longest = rep["longest"].as_array().unwrap_or(&empty);
    let mut findings = vec![json!({"id": "variants", "text": tx("f-variants", json!({"del": num(&rep["deletion"]["n"]), "delb": num(&rep["deletion"]["bases"]), "dup": num(&rep["duplication"]["n"]), "dupb": num(&rep["duplication"]["bases"]), "filtered": num(&rep["filtered"])})), "certainty": {"level": "partial"}, "source": src("pass")})];
    if rep["duplication"]["n"].as_u64().unwrap_or(0) > 0 {
        findings.push(json!({"id": "dup", "text": k("f-dup"), "certainty": {"level": "partial"}, "source": src("duplication")}));
    }
    if let Some(n) = rep["deletion"]["unsure"].as_u64().filter(|n| *n > 0) {
        findings.push(json!({"id": "unsure", "text": tx("f-unsure", json!({"n": thousands(n), "all": num(&rep["deletion"]["n"])})), "certainty": {"level": "partial"}, "source": src("deletion.unsure")}));
    }
    let absent: Vec<&str> = rep["contigs_without_reads"].as_array().unwrap_or(&empty).iter().filter_map(|x| x.as_str()).collect();
    if !absent.is_empty() {
        findings.push(json!({"id": "absent", "text": tx("f-absent", json!({"contigs": absent.join(", ")})), "certainty": {"level": "certain"}, "source": src("contigs_without_reads")}));
    }
    if let Some(x) = longest.first().filter(|x| x["unsure"] == false) {
        findings.push(json!({"id": "large", "text": tx("f-large", json!({"contig": x["contig"], "len": num(&x["length"]), "copies": x["copies"]})), "certainty": {"level": "partial"}, "source": src("longest")}));
    }
    if rep["copies_x"].is_number() && rep["copies_y"].is_number() {
        findings.push(json!({"id": "sex", "text": tx("f-sex", json!({"x": rep["ploidy_x"], "y": rep["ploidy_y"]})), "certainty": {"level": "certain"}, "source": src("ploidy_x")}));
    }
    let col = |ks: &[&str]| ks.iter().map(|x| k(x)).collect::<Vec<_>>();
    let rows: Vec<Value> = longest.iter().map(|x| json!([x["contig"], x["start"], x["end"], k(&format!("k-{}", x["kind"].as_str().unwrap_or(""))), x["length"], k(if x["unsure"] == true { "k-unsure" } else { "k-sure" }), x["copies"], x["normal"], x["measured"]])).collect();
    let contigs: Vec<Value> = rep["contigs"].as_array().unwrap_or(&empty).iter().map(|c| json!([c["contig"], c["deletion"], c["duplication"]])).collect();
    let points: Vec<Value> = rep["contigs"].as_array().unwrap_or(&empty).iter().flat_map(|c| c["profile"].as_array().into_iter().flatten().enumerate().map(|(i, v)| (json!(format!("{}:{i}", c["contig"].as_str().unwrap_or(""))), v.clone())).collect::<Vec<_>>()).map(|p| json!([p.0, p.1])).collect();
    let results = json!([
        {"id": "profile", "kind": "chart", "title": k("c-profile"), "chart": {"type": "scatter", "x": {"label": k("ax-pos"), "values": points.iter().map(|p| p[0].clone()).collect::<Vec<_>>()}, "y": {"label": k("ax-copies"), "values": points.iter().map(|p| p[1].clone()).collect::<Vec<_>>()}}},
        {"id": "longest", "kind": "table", "title": k("t-longest"), "columns": col(&["col-contig", "col-start", "col-end", "col-kind", "col-length", "col-sure", "col-copies", "col-normal", "col-measured"]), "rows": rows},
        {"id": "contigs", "kind": "table", "title": k("t-contigs"), "columns": col(&["col-contig", "k-deletion", "k-duplication"]), "rows": contigs},
    ]);
    let (reads, noise) = (rep["reads_per_bin"].as_f64(), rep["noise"].as_f64());
    let quality = vec![
        json!({"id": "reads", "label": k("q-reads"), "value": rep["reads_per_bin"], "ok": reads.map(|d| d >= MIN_READS), "requirement": k("q-reads-req")}),
        json!({"id": "noise", "label": k("q-noise"), "value": rep["noise"], "ok": noise.map(|d| d <= MAX_NOISE), "requirement": k("q-noise-req")}),
    ];
    let mut quality = quality;
    if let Some(e) = rep["without_reads"].as_f64() {
        quality.push(json!({"id": "empty", "label": k("q-empty"), "value": (e * 1000.0).round() / 10.0, "ok": e <= MAX_EMPTY, "requirement": k("q-empty-req")}));
    }
    let ok = quality.iter().all(|q| q["ok"].as_bool() != Some(false));
    let mut validation: Vec<Value> = VALIDATION.iter().map(|v| json!({"id": format!("{}-{}", v.0, v.1), "text": tx("val", json!({"tool": v.0, "kind": k(&format!("k-{}", v.1)), "tp": v.2, "fp": v.3, "fn": v.4})), "source": "validation/results/cnv_hg002.tsv"})).collect();
    validation.push(json!({"id": "note", "text": k("val-note")}));
    let mut limits: Vec<Value> = ["limit-repeats", "limit-dup", "limit-ends", "limit-mosaic"].iter().map(|x| json!({"text": k(x), "sample": false})).collect();
    if !ok {
        limits.push(json!({"text": k("limit-low-depth"), "sample": true}));
    }
    vec![
        ("findings", json!(findings)),
        ("results", results),
        ("quality", json!({"ok": ok, "items": quality})),
        ("meaning", json!([k("m-count"), k("m-confirm")])),
        ("method", json!({"text": k("method-text"), "paper": {"text": tx("method-paper", json!({"link": REPO})), "url": REPO}})),
        ("validation", json!(validation)),
        ("limits", json!(limits)),
        (
            "references",
            json!([
                {"id": "call-wgs", "apa": format!("Jungwirth, P. (2026). call-wgs: variants from whole-genome sequencing (Version {}) [Computer software].", rep["version"].as_str().unwrap_or("")), "url": REPO},
                {"id": "cnvkit", "apa": "Talevich, E., Shain, A. H., Botton, T., & Bastian, B. C. (2016). CNVkit: Genome-wide copy number detection and visualization from targeted DNA sequencing. PLOS Computational Biology, 12(4), e1004873.", "doi": "10.1371/journal.pcbi.1004873"},
            ]),
        ),
    ]
}

/// all messages of one language in Fluent syntax: the shared headings and the own ones
pub fn ftl(de: bool) -> String {
    crate::report::MSG.iter().filter(|m| m.0.starts_with("sec-")).chain(MSG).map(|(k, d, e)| format!("{k} = {}\n", if de { d } else { e })).collect()
}

#[cfg(test)]
mod tests {
    /// the numbers shown are those of validation/results/cnv_hg002.tsv, also in the README
    #[test]
    fn validation_numbers() {
        let root = env!("CARGO_MANIFEST_DIR");
        let t = std::fs::read_to_string(format!("{root}/validation/results/cnv_hg002.tsv")).unwrap();
        let readme = std::fs::read_to_string(format!("{root}/README.md")).unwrap();
        for v in super::VALIDATION {
            let l: Vec<&str> = t.lines().map(|l| l.split('\t').collect::<Vec<_>>()).find(|f| f[0] == v.0 && f[1] == v.1).unwrap();
            assert_eq!((l[2].parse(), l[3].parse(), l[4].parse()), (Ok(v.2), Ok(v.3), Ok(v.4)), "{} {}", v.0, v.1);
            let want = format!("| {} | {} | {} |", v.2, v.3, v.4);
            assert!(readme.contains(&want), "README lacks {want}");
        }
    }
}
