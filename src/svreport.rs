//! The report part of `call-wgs sv` (schema `genome.report.v1`), from PREFIX.json with the schema
//! `genome.sv.v1`. Same structure as the part of `call-wgs call` (report.rs).
use crate::report::{REPO, thousands};
use serde_json::{Value, json};

/// variants of 50 bases or more in HG002 against the Q100 truth
/// (validation/results/sv_hg002.tsv, a test compares): tool, real ones found, false ones, missed
pub const VALIDATION: [(&str, u64, u64, u64); 3] = [("call-wgs", 1102, 174, 2087), ("manta", 710, 131, 2479), ("delly", 359, 124, 2830)];

/// (key, German, English); keys of report.rs that start with "sec-" are shared
pub const MSG: &[(&str, &str, &str)] = &[
    ("title", "Strukturvarianten ab 50 Basen", "Structural variants from 50 bases up"),
    ("ruo", "Nur für Forschung (RUO). Kein Medizinprodukt. Diese Seite zählt Strukturvarianten; was eine einzelne bedeutet, sagt erst die Annotation, und jede medizinische Entscheidung braucht ärztliche Beratung und einen Labortest.", "Research use only (RUO). Not a medical device. This page counts structural variants; what a single one means comes from the annotation, and any medical decision needs medical counselling and a laboratory test."),
    ("f-variants", "{ $del } Deletionen, { $ins } Insertionen, { $dup } Duplikationen und { $inv } Inversionen ({ $filtered } weitere verworfen, mit Grund in der VCF)", "{ $del } deletions, { $ins } insertions, { $dup } duplications and { $inv } inversions ({ $filtered } more rejected, with the reason in the VCF)"),
    ("f-unsure", "Davon unsicher (Kennzeichen UNSURE): { $n } von { $all }. Bei ihnen ist die Variante oder der Genotyp weniger als 96,5 % wahrscheinlich, zu wenige Fragmente tragen sie, oder ihre Art wurde nie an einer Wahrheit geprüft.", "Of these unsure (flag UNSURE): { $n } of { $all }. The variant or its genotype is less than 96.5 % probable, too few fragments carry it, or its kind was never checked against a truth."),
    ("f-depth", "Mittlere Lesetiefe: { $v }x (ohne Duplikate, Mapping-Qualität ab 30)", "Mean read depth: { $v }x (without duplicates, mapping quality 30 or more)"),
    ("f-missed", "Mit kurzen Reads bleibt der größere Teil der Strukturvarianten unsichtbar: Im Vergleich mit HG002 wurden { $found } von { $all } gefunden. Fehlt eine Variante hier, ist sie nicht ausgeschlossen.", "Short reads miss the larger part of the structural variants: in the comparison with HG002, { $found } of { $all } were found. A variant that is not listed here is not ruled out."),
    ("t-kinds", "Varianten nach Art", "Variants by kind"),
    ("t-longest", "Die längsten Varianten, sichere zuerst", "The longest variants, sure ones first"),
    ("t-contigs", "Varianten je Chromosom", "Variants per chromosome"),
    ("c-sizes", "Länge der Varianten", "Length of the variants"),
    ("ax-size", "Länge in Basen, ab", "length in bases, from"),
    ("ax-n", "Varianten", "variants"),
    ("col-kind", "Art", "Kind"),
    ("col-n", "Anzahl", "Number"),
    ("col-het", "heterozygot", "heterozygous"),
    ("col-hom", "homozygot", "homozygous"),
    ("col-contig", "Chromosom", "Chromosome"),
    ("col-start", "Beginn", "Start"),
    ("col-end", "Ende", "End"),
    ("col-length", "Länge", "Length"),
    ("col-gt", "Genotyp", "Genotype"),
    ("col-reads", "Fragmente mit / ohne", "Fragments with / without"),
    ("col-p", "Wahrscheinlichkeit", "Probability"),
    ("col-sure", "Sicherheit", "Certainty"),
    ("k-sure", "sicher", "sure"),
    ("v-open", "unbekannt", "not known"),
    ("k-unsure", "unsicher", "unsure"),
    ("k-deletion", "Deletion", "Deletion"),
    ("k-insertion", "Insertion", "Insertion"),
    ("k-duplication", "Duplikation", "Duplication"),
    ("k-inversion", "Inversion", "Inversion"),
    ("q-depth", "Mittlere Tiefe", "Mean depth"),
    ("q-depth-req", "ab 25x; geprüft wurde mit 35x", "25x or more; validated at 35x"),
    ("q-library", "Länge der Fragmente (Median)", "Length of the fragments (median)"),
    ("q-library-req", "250 bis 800 Basen; geprüft wurde mit etwa 400", "250 to 800 bases; validated with about 400"),
    ("m-count", "Ein menschliches Genom trägt etwa 25 000 Strukturvarianten, die meisten in Wiederholungen und ohne bekannte Wirkung. Kurze Reads zeigen davon einen Teil.", "A human genome carries about 25,000 structural variants, most of them in repeats and without a known effect. Short reads show a part of them."),
    ("m-confirm", "Eine Strukturvariante, die für eine Frage wichtig ist, sollte in den Reads angesehen und mit einem zweiten Verfahren bestätigt werden (PCR, MLPA, Array oder lange Reads).", "A structural variant that matters for a question should be looked at in the reads and confirmed by a second method (PCR, MLPA, array or long reads)."),
    ("method-text", "Reads, die an derselben Stelle abgeschnitten sind oder lange Lücken tragen, zeigen einen Bruchpunkt. Von dort wird die Sequenz aus den Reads und ihren Partnern verlängert, bis sie wieder auf die Referenz trifft; daraus folgen Art, Länge und Sequenz. Jedes Fragment wird mit der Referenz und mit der Variante verglichen und bestimmt den Genotyp. Zwei gelernte Modelle (trainiert auf HG002, chr17-20) bewerten Variante und Genotyp.", "Reads that are clipped at the same place or carry long gaps show a breakpoint. From there the sequence is extended from the reads and their mates until it meets the reference again, which gives kind, length and sequence. Every fragment is compared with the reference and with the variant and decides the genotype. Two learned models (trained on HG002, chr17-20) judge variant and genotype."),
    ("method-paper", "Programm und Messungen: { $link }", "Program and measurements: { $link }"),
    ("val", "{ $tool }: { $tp } echte gefunden, { $fp } falsche, { $fn } übersehen (HG002, 35x, chr12, 13 und 14, gegen die Q100-Wahrheit v0.9)", "{ $tool }: { $tp } real ones found, { $fp } false, { $fn } missed (HG002, 35x, chr12, 13 and 14, against the Q100 truth v0.9)"),
    ("val-note", "Diese Chromosomen dienten nicht zum Lernen, sind aber nicht mehr ungesehen: Es ist ihre zweite Messung. Dazu kommen Insertionen, von denen nur beide Enden bekannt sind: 100 echte, 4 falsche (Manta 78 und 4). Trainiert wurde auf anderen Chromosomen derselben Probe. Eine Messung an einer ungesehenen Probe steht aus.", "No model was trained on these chromosomes, but they are not unseen any more: this is their second measurement. Insertions of which only both ends are known come on top: 100 real, 4 false (Manta 78 and 4). The models were trained on other chromosomes of the same sample. A measurement on an unseen sample is still to come."),
    ("limit-missed", "Längenänderungen in Tandem-Wiederholungen, die länger als ein Read sind, werden meist nicht gefunden. Bei langen Insertionen sind oft nur beide Enden bekannt; dann steht als Länge „unbekannt“.", "Length changes in tandem repeats longer than a read are mostly not found. Of long insertions often only both ends are known; their length is then given as not known."),
    ("limit-kinds", "Inversionen und Duplikationen ab 5 000 Basen sind noch nicht gegen eine Wahrheit gemessen. Translokationen und Kopienzahlen stehen hier nicht.", "Inversions and duplications of 5,000 bases or more have not been measured against a truth yet. Translocations and copy numbers are not here."),
    ("limit-low-depth", "Die mittlere Tiefe liegt unter dem geprüften Bereich; mehr Varianten als angegeben können fehlen.", "The mean depth lies below the validated range; more variants than stated may be missing."),
];

const MIN_DEPTH: f64 = 25.0;
pub const KINDS: [&str; 4] = ["deletion", "insertion", "duplication", "inversion"];

/// findings, results, quality and the other fields that differ from the part of `call`
pub fn fields(rep: &Value, file: &str) -> Vec<(&'static str, Value)> {
    let tx = |key: &str, args: Value| json!({"key": key, "args": args});
    let k = |key: &str| json!({"key": key});
    let num = |v: &Value| thousands(v.as_u64().unwrap_or(0));
    let src = |p: &str| json!({"file": file, "path": p});
    let empty = vec![];
    let own = VALIDATION[0];
    let mut findings = vec![
        json!({"id": "variants", "text": tx("f-variants", json!({"del": num(&rep["deletion"]["n"]), "ins": num(&rep["insertion"]["n"]), "dup": num(&rep["duplication"]["n"]), "inv": num(&rep["inversion"]["n"]), "filtered": num(&rep["filtered"])})), "certainty": {"level": "partial"}, "source": src("pass")}),
        json!({"id": "missed", "text": tx("f-missed", json!({"found": thousands(own.1), "all": thousands(own.1 + own.3)})), "certainty": {"level": "partial"}, "source": src("pass")}),
    ];
    let unsure: u64 = KINDS.iter().filter_map(|p| rep[p]["unsure"].as_u64()).sum();
    if unsure > 0 {
        findings.insert(1, json!({"id": "unsure", "text": tx("f-unsure", json!({"n": thousands(unsure), "all": num(&rep["pass"])})), "certainty": {"level": "partial"}, "source": src("deletion.unsure")}));
    }
    let depth = rep["depth"].as_f64();
    if let Some(d) = depth {
        findings.push(json!({"id": "depth", "text": tx("f-depth", json!({"v": d})), "certainty": {"level": "certain"}, "source": src("depth")}));
    }
    let col = |ks: &[&str]| ks.iter().map(|x| k(x)).collect::<Vec<_>>();
    let kinds: Vec<Value> = KINDS.iter().map(|p| json!([k(&format!("k-{p}")), rep[p]["n"], rep[p]["het"], rep[p]["hom"]])).collect();
    let longest: Vec<Value> = rep["longest"].as_array().unwrap_or(&empty).iter().map(|x| json!([x["contig"], x["start"], x["end"], k(&format!("k-{}", x["kind"].as_str().unwrap_or(""))), if x["open"] == true { k("v-open") } else { x["length"].clone() }, k(if x["unsure"] == true { "k-unsure" } else { "k-sure" }), x["gt"], format!("{} / {}", x["alt"], x["ref"]), x["p"]])).collect();
    let contigs: Vec<Value> = rep["contigs"].as_array().unwrap_or(&empty).iter().map(|c| json!([c["contig"], c["deletion"], c["insertion"], c["duplication"], c["inversion"]])).collect();
    let sizes: Vec<u64> = (0..rep["size_from"].as_array().map_or(0, |s| s.len())).map(|i| KINDS.iter().map(|p| rep[p]["sizes"][i].as_u64().unwrap_or(0)).sum()).collect();
    let results = json!([
        {"id": "kinds", "kind": "table", "title": k("t-kinds"), "columns": col(&["col-kind", "col-n", "col-het", "col-hom"]), "rows": kinds},
        {"id": "sizes", "kind": "chart", "title": k("c-sizes"), "chart": {"type": "bar", "x": {"label": k("ax-size"), "values": rep["size_from"]}, "y": {"label": k("ax-n"), "values": sizes}}},
        {"id": "longest", "kind": "table", "title": k("t-longest"), "columns": col(&["col-contig", "col-start", "col-end", "col-kind", "col-length", "col-sure", "col-gt", "col-reads", "col-p"]), "rows": longest},
        {"id": "contigs", "kind": "table", "title": k("t-contigs"), "columns": col(&["col-contig", "k-deletion", "k-insertion", "k-duplication", "k-inversion"]), "rows": contigs},
    ]);
    let frag = rep["library"]["median"].as_f64();
    let quality = vec![
        json!({"id": "depth", "label": k("q-depth"), "value": rep["depth"], "ok": depth.map(|d| d >= MIN_DEPTH), "requirement": k("q-depth-req")}),
        json!({"id": "library", "label": k("q-library"), "value": frag, "ok": frag.map(|d| (250.0..=800.0).contains(&d)), "requirement": k("q-library-req")}),
    ];
    let ok = quality.iter().all(|q| q["ok"].as_bool() != Some(false));
    let mut validation: Vec<Value> = VALIDATION.iter().map(|v| json!({"id": v.0, "text": tx("val", json!({"tool": v.0, "tp": v.1, "fp": v.2, "fn": v.3})), "source": "validation/results/sv_hg002.tsv"})).collect();
    validation.push(json!({"id": "note", "text": k("val-note")}));
    let mut limits: Vec<Value> = ["limit-missed", "limit-kinds"].iter().map(|x| json!({"text": k(x), "sample": false})).collect();
    if depth.is_some_and(|d| d < MIN_DEPTH) {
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
                {"id": "manta", "apa": "Chen, X., Schulz-Trieglaff, O., Shaw, R., et al. (2016). Manta: rapid detection of structural variants and indels for germline and cancer sequencing applications. Bioinformatics, 32(8), 1220–1222.", "doi": "10.1093/bioinformatics/btv710"},
                {"id": "delly", "apa": "Rausch, T., Zichner, T., Schlattl, A., et al. (2012). DELLY: structural variant discovery by integrated paired-end and split-read analysis. Bioinformatics, 28(18), i333–i339.", "doi": "10.1093/bioinformatics/bts378"},
                {"id": "truvari", "apa": "English, A. C., Menon, V. K., Gibbs, R. A., Metcalf, G. A., & Sedlazeck, F. J. (2022). Truvari: refined structural variant comparison preserves allelic diversity. Genome Biology, 23, 271.", "doi": "10.1186/s13059-022-02840-6"},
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
    use super::*;

    /// every key of a part has a message in both languages, and every argument is filled
    #[test]
    fn part_complete() {
        let v = crate::sv::Sv { chrom: "chr1".into(), start: 1000, end: 1400, kind: crate::sv::Kind::Del, len: 400, ins: vec![], gt: (0, 1), gq: 50, qual: 60.0, alt: 12, refc: 14, feat: vec![], filter: "PASS", gt_prob: Some(0.99), prob: 0.97, open: 0 };
        let mut rep = crate::sv::counts(&[v], &[("chr1".into(), 0, 10_000)]);
        assert_eq!((rep["deletion"]["n"].as_u64(), rep["deletion"]["sizes"][2].as_u64(), rep["longest"][0]["start"].as_u64()), (Some(1), Some(1), Some(1001)));
        for (k, x) in [("schema", json!(crate::sv::SCHEMA)), ("version", json!("9")), ("sample", json!("S1")), ("reference", json!({"name": "r.fa", "build": "GRCh38"})), ("regions", json!("all chromosomes")), ("depth", json!(12.0)), ("library", json!({"median": 400.0, "sd": 90.0}))] {
            rep[k] = x;
        }
        let dir = std::env::temp_dir().join(format!("callwgs-svreport-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("S1").to_string_lossy().into_owned();
        std::fs::write(format!("{p}.json"), rep.to_string()).unwrap();
        crate::html::write(&p).unwrap();
        let part: Value = serde_json::from_str(&std::fs::read_to_string(format!("{p}.report.json")).unwrap()).unwrap();
        assert_eq!(part["quality"]["ok"], false);
        for de in [true, false] {
            let t = crate::report::text(&part, de);
            assert!(!t.contains("{ $") && !t.contains("[sec-") && !t.contains("[k-") && !t.contains("[col-") && !t.contains("[f-"), "{t}");
        }
        let page = std::fs::read_to_string(format!("{p}.html")).unwrap();
        assert!(page.contains("1 001") || page.contains("1\u{202f}001"));
        std::fs::remove_dir_all(&dir).ok();
    }

    /// the numbers shown are those of validation/results/sv_hg002.tsv, also in the README
    #[test]
    fn validation_numbers() {
        let root = env!("CARGO_MANIFEST_DIR");
        let t = std::fs::read_to_string(format!("{root}/validation/results/sv_hg002.tsv")).unwrap();
        let readme = std::fs::read_to_string(format!("{root}/README.md")).unwrap();
        for v in VALIDATION {
            let l: Vec<&str> = t.lines().map(|l| l.split('\t').collect::<Vec<_>>()).find(|f| f[0] == v.0 && f[1] != "check").unwrap();
            assert_eq!((l[2].parse(), l[3].parse(), l[4].parse()), (Ok(v.1), Ok(v.2), Ok(v.3)), "{}", v.0);
            let want = format!("| {} | {} | {} |", v.1, v.2, v.3);
            assert!(readme.contains(&want), "README lacks {want}");
        }
        let t = std::fs::read_to_string(format!("{root}/validation/results/sv_open_hg002.tsv")).unwrap();
        for l in ["call-wgs\tchr12-14\t100\t4\t", "manta\tchr12-14\t78\t4\t"] {
            assert!(t.contains(l), "{l}");
        }
        assert!(readme.contains("another 100 real ones and 4 false ones, Manta 78 and 4"));
    }
}
