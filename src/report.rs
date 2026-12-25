//! `PREFIX.report.json`: the report part of a run (schema `genome.report.v1`). It holds the
//! presentation of the result, derived only from `PREFIX.json` (and, when it is there, the run
//! log): head, key findings, result tables and charts as data, run quality, method, validation,
//! limits and references. Texts are message keys with arguments; the messages in German and English
//! (Fluent syntax) travel in the part, so either language can be set without a new run. The overall
//! report of Genome assembles such parts and computes nothing itself.
use serde_json::{Map, Value, json};

pub const SCHEMA: &str = "genome.report.v1";
pub const REPO: &str = "https://github.com/pjlabsdev/call-wgs";

/// errors against GIAB v4.2.1 (validation/results, a test compares): sample, then false negatives +
/// false positives of call-wgs and GATK HaplotypeCaller
pub struct Val {
    pub sample: &'static str,
    pub snv: (u64, u64),
    pub indel: (u64, u64),
    /// neither trained on nor used for settings before it was measured, once; chr12, the
    /// others chr20
    pub unseen: bool,
}
impl Val {
    fn source(&self) -> &'static str {
        if self.unseen { "validation/results/chr12_v421.tsv" } else { "validation/results/chr20_v421.tsv" }
    }
}
pub const VALIDATION: [Val; 4] = [
    Val { sample: "HG006", snv: (2313, 3995), indel: (738, 930), unseen: true },
    Val { sample: "HG007", snv: (1741, 3004), indel: (590, 743), unseen: true },
    Val { sample: "HG003", snv: (357, 1109), indel: (73, 135), unseen: false },
    Val { sample: "HG004", snv: (367, 1183), indel: (103, 199), unseen: false },
];

/// HG006 and HG007 together, chr12, calls without UNSURE: false ones and all, SNV and indel
pub const SURE: [(u64, u64); 2] = [(16, 299_184), (6, 38_652)];

/// lowest mean depth the validation covers well (samples of 30x and 35x were measured)
const MIN_DEPTH: f64 = 25.0;
/// fewer SNVs than this say nothing about Ts/Tv
const MIN_SNV: u64 = 20_000;

/// (key, German, English); `{ $name }` is an argument
pub const MSG: &[(&str, &str, &str)] = &[
    ("title", "Varianten: SNVs und kleine Indels", "Variants: SNVs and small indels"),
    ("ruo", "Nur für Forschung (RUO). Kein Medizinprodukt. Diese Seite zählt Varianten; was eine einzelne Variante bedeutet, sagt erst die Annotation, und jede medizinische Entscheidung braucht ärztliche Beratung und einen Labortest.", "Research use only (RUO). Not a medical device. This page counts variants; what a single variant means comes from the annotation, and any medical decision needs medical counselling and a laboratory test."),
    ("sec-findings", "Kernaussagen", "Key findings"),
    ("sec-results", "Ergebnisse", "Results"),
    ("sec-quality", "Qualität des Laufs", "Run quality"),
    ("sec-meaning", "Bedeutung", "Meaning"),
    ("sec-method", "Methode", "Method"),
    ("sec-validation", "Validierungsstand", "Validation"),
    ("sec-limits", "Grenzen", "Limits"),
    ("sec-references", "Literatur", "References"),
    ("f-variants", "{ $snv } SNVs und { $indel } kleine Indels ohne Filter ({ $filtered } weitere Datensätze verworfen, mit Grund in der VCF)", "{ $snv } SNVs and { $indel } small indels passed ({ $filtered } more records rejected, with the reason in the VCF)"),
    ("f-tstv", "Verhältnis Transitionen zu Transversionen (Ts/Tv): { $v }", "Ratio of transitions to transversions (Ts/Tv): { $v }"),
    ("f-hethom", "Verhältnis heterozygoter zu homozygoten SNVs: { $v }", "Ratio of heterozygous to homozygous SNVs: { $v }"),
    ("f-unsure", "Davon unsicher (Kennzeichen UNSURE): { $snv } SNVs und { $indel } andere. Variante oder Genotyp sind weniger als 99,5 % wahrscheinlich, oder einzelne Reads sprechen dagegen; vor jeder Verwendung prüfen.", "Of these unsure (flag UNSURE): { $snv } SNVs and { $indel } others. The variant or the genotype is less than 99.5 % probable, or some of the reads speak against it; check them before any use."),
    ("f-low", "{ $pct } % der Basen ({ $n }) haben weniger als { $below } brauchbare Reads. Steht dort keine Variante, heißt das nicht, dass keine da ist. Die Stellen stehen in { $bed }.", "{ $pct } % of the bases ({ $n }) have fewer than { $below } usable reads. No variant there does not mean that there is none. The places are listed in { $bed }."),
    ("f-depth", "Mittlere Lesetiefe der Autosomen: { $v }x (ohne Duplikate, Mapping-Qualität ab 30)", "Mean read depth of the autosomes: { $v }x (without duplicates, mapping quality 30 or more)"),
    ("f-sex-XX", "Geschlechtschromosomen: XX (Tiefe X/Autosomen { $x }, Y/Autosomen { $y })", "Sex chromosomes: XX (depth X/autosomes { $x }, Y/autosomes { $y })"),
    ("f-sex-XY", "Geschlechtschromosomen: XY (Tiefe X/Autosomen { $x }, Y/Autosomen { $y })", "Sex chromosomes: XY (depth X/autosomes { $x }, Y/autosomes { $y })"),
    ("f-sex-unclear", "Geschlechtschromosomen: weder XX noch XY eindeutig (Tiefe X/Autosomen { $x }, Y/Autosomen { $y })", "Sex chromosomes: neither XX nor XY clearly (depth X/autosomes { $x }, Y/autosomes { $y })"),
    ("t-kinds", "Varianten nach Art", "Variants by kind"),
    ("t-contigs", "Varianten je Chromosom", "Variants per chromosome"),
    ("t-filters", "Verworfene Datensätze nach Filter", "Rejected records by filter"),
    ("c-lengths", "Länge der Indels", "Length of the indels"),
    ("c-af", "Anteil der Variante bei heterozygoten SNVs", "Allele fraction of heterozygous SNVs"),
    ("col-kind", "Art", "Kind"),
    ("col-n", "Anzahl", "Number"),
    ("col-het", "heterozygot", "heterozygous"),
    ("col-hom", "homozygot", "homozygous"),
    ("col-contig", "Chromosom", "Chromosome"),
    ("col-depth", "Tiefe", "Depth"),
    ("col-indel", "Indel", "Indel"),
    ("col-filter", "Filter", "Filter"),
    ("col-why", "Grund", "Reason"),
    ("ax-len", "Länge in Basen (negativ: Deletion)", "length in bases (negative: deletion)"),
    ("ax-af", "Anteil der Reads mit der Variante", "fraction of the reads with the variant"),
    ("ax-n", "Varianten", "variants"),
    ("k-snv", "SNV", "SNV"),
    ("k-ins", "Insertion", "Insertion"),
    ("k-del", "Deletion", "Deletion"),
    ("k-other", "gemischt oder mehrere Basen", "mixed or several bases"),
    ("w-ML", "vom gelernten Modell als Fehlruf eingestuft", "judged a false call by the learned model"),
    ("w-QD", "Qualität je Read mit der Variante zu niedrig", "quality per read with the variant too low"),
    ("w-FS", "Variante fast nur auf einem Strang", "variant almost only on one strand"),
    ("w-Strand", "nur Reads einer Richtung zeigen die Variante, viele der anderen nicht", "only reads of one strand show the variant, many of the other do not"),
    ("w-other", "siehe Kopf der VCF", "see the header of the VCF"),
    ("q-depth", "Mittlere Tiefe der Autosomen", "Mean depth of the autosomes"),
    ("q-depth-req", "ab 25x; geprüft wurde mit 30x und 35x", "25x or more; validated at 30x and 35x"),
    ("q-tstv", "Ts/Tv der SNVs", "Ts/Tv of the SNVs"),
    ("q-tstv-req", "1,9 bis 2,2 im ganzen Genom; Fehlrufe ziehen den Wert nach unten", "1.9 to 2.2 in the whole genome; false calls pull it down"),
    ("q-sex", "Geschlechtschromosomen", "Sex chromosomes"),
    ("q-sex-req", "XX oder XY nach der Tiefe eindeutig", "XX or XY clear from the depth"),
    ("m-count", "Ein menschliches Genom weicht an etwa 4 bis 5 Millionen Stellen von der Referenz ab; fast alle sind harmlos. Die Zahl selbst ist kein Befund.", "A human genome differs from the reference at about 4 to 5 million sites; nearly all are harmless. The number itself is no finding."),
    ("m-hethom", "Das Verhältnis heterozygot zu homozygot hängt von der Herkunft ab (etwa 1,3 bis 2,2). Ein deutlich niedrigerer Wert kann auf verwandte Eltern deuten, ein deutlich höherer auf Fremd-DNA in der Probe.", "The ratio of heterozygous to homozygous depends on ancestry (about 1.3 to 2.2). A clearly lower value can point to related parents, a clearly higher one to foreign DNA in the sample."),
    ("method-text", "Kandidaten aus den Alignments, lokale De-Bruijn-Assemblierung der Haplotypen, Pair-HMM je Read und Haplotyp und diploide Genotypen nach dem Vorbild von GATK HaplotypeCaller. Zwei gelernte Modelle (Entscheidungsbäume, trainiert auf HG002, HG001 und HG005) verwerfen Fehlrufe und prüfen den Genotyp.", "Candidates from the alignments, local de Bruijn assembly of the haplotypes, a pair-HMM for each read and haplotype and diploid genotypes, after the model of GATK HaplotypeCaller. Two learned models (decision trees trained on HG002, HG001 and HG005) reject false calls and check the genotype."),
    ("method-paper", "Programm und Messungen: { $link }", "Program and measurements: { $link }"),
    ("val-unseen", "{ $sample }, chr12, 30x, gegen GIAB v4.2.1: SNV { $snv } Fehler (GATK HaplotypeCaller { $snv_gatk }), Indel { $indel } Fehler (GATK { $indel_gatk }); Fehler = übersehene plus falsche Varianten. Ungesehen: Dieses Chromosom dieser Probe diente nicht zum Lernen oder Einstellen, einmal gemessen.", "{ $sample }, chr12, 30x, against GIAB v4.2.1: SNV { $snv } errors (GATK HaplotypeCaller { $snv_gatk }), indel { $indel } errors (GATK { $indel_gatk }); errors = missed plus false variants. Unseen: this chromosome of this sample served neither for training nor for settings, measured once."),
    ("val-sure", "Ohne die Funde mit UNSURE (HG006 und HG007, chr12): { $snv_fp } falsche von { $snv_n } SNVs und { $indel_fp } falsche von { $indel_n } Indels. Gekennzeichnet sind dort etwa 10 % der SNVs und 28 % der Indels.", "Without the calls marked UNSURE (HG006 and HG007, chr12): { $snv_fp } false of { $snv_n } SNVs and { $indel_fp } false of { $indel_n } indels. About 10 % of the SNVs and 28 % of the indels there are marked."),
    ("val", "{ $sample }, chr20, 35x, gegen GIAB v4.2.1: SNV { $snv } Fehler (GATK HaplotypeCaller { $snv_gatk }), Indel { $indel } Fehler (GATK { $indel_gatk }); Fehler = übersehene plus falsche Varianten. An dieser Probe wurden Einstellungen ausgewählt, sie ist nicht ungesehen.", "{ $sample }, chr20, 35x, against GIAB v4.2.1: SNV { $snv } errors (GATK HaplotypeCaller { $snv_gatk }), indel { $indel } errors (GATK { $indel_gatk }); errors = missed plus false variants. Settings were chosen on this sample, so it is not unseen."),
    ("limit-regions", "Die Prüfung gilt für die GIAB-Vergleichsregionen der Autosomen. In Zentromeren, segmentalen Duplikationen und langen Wiederholungen sind kurze Reads oft nicht eindeutig; dort sind die Rufe unsicherer.", "The validation holds for the GIAB benchmark regions of the autosomes. In centromeres, segmental duplications and long repeats short reads are often ambiguous; calls there are less certain."),
    ("limit-size", "Nur SNVs und kleine Indels (bis etwa 50 Basen, mit der Assemblierung einzelne längere). Große Deletionen, Duplikationen, Inversionen und Kopienzahlen stehen hier nicht.", "SNVs and small indels only (up to about 50 bases, a few longer ones from the assembly). Large deletions, duplications, inversions and copy numbers are not here."),
    ("limit-sexchr", "Alle Chromosomen werden diploid gerufen, auch X, Y und die mitochondriale DNA: bei XY steht eine Variante auf X oder Y als 1/1, und Heteroplasmien der mitochondrialen DNA werden nicht gemessen.", "All chromosomes are called as diploid, also X, Y and the mitochondrial DNA: with XY a variant on X or Y is written as 1/1, and heteroplasmy of the mitochondrial DNA is not measured."),
    ("limit-low-depth", "Die mittlere Tiefe liegt unter dem geprüften Bereich; mehr Varianten als angegeben können fehlen.", "The mean depth lies below the validated range; more variants than stated may be missing."),
    ("limit-build", "Die Referenz ist weder GRCh38 noch GRCh37; geprüft wurde nur mit GRCh38.", "The reference is neither GRCh38 nor GRCh37; only GRCh38 was validated."),
];

fn tx(key: &str, args: Value) -> Value {
    if args.as_object().is_none_or(|m| m.is_empty()) { json!({"key": key}) } else { json!({"key": key, "args": args}) }
}

/// all messages of one language in Fluent syntax
pub fn ftl(de: bool) -> String {
    MSG.iter().map(|(k, d, e)| format!("{k} = {}\n", if de { d } else { e })).collect()
}

/// a message with its arguments, from the Fluent text of the part (one line per message)
pub fn resolve(ftl: &str, t: &Value) -> String {
    let key = t["key"].as_str().unwrap_or("");
    let Some(mut s) = ftl.lines().find_map(|l| l.strip_prefix(key).and_then(|r| r.strip_prefix(" = ")).map(|x| x.to_string())) else {
        return format!("[{key}]");
    };
    if let Some(args) = t["args"].as_object() {
        for (k, v) in args {
            let v = if v.is_object() { resolve(ftl, v) } else { v.as_str().map(|x| x.to_string()).unwrap_or_else(|| v.to_string()) };
            s = s.replace(&format!("{{ ${k} }}"), &v);
        }
    }
    s
}

fn s(v: &Value) -> String {
    v.as_str().unwrap_or("").to_string()
}

fn u(v: &Value) -> u64 {
    v.as_u64().unwrap_or(0)
}

pub fn crc(bytes: &[u8]) -> String {
    let mut c = flate2::Crc::new();
    c.update(bytes);
    format!("{:08x}", c.sum())
}

/// the header of the run log next to the result, when there is one, and its last time stamp
pub fn log_info(prefix: &str) -> (Option<Value>, Option<f64>) {
    let Ok(t) = std::fs::read_to_string(format!("{prefix}.log.jsonl")) else { return (None, None) };
    let ev: Vec<Value> = t.lines().filter_map(|l| serde_json::from_str(l).ok()).collect();
    let head = ev.iter().find(|e| e["kind"] == "header").cloned();
    let end = ev.iter().filter_map(|e| e["t"].as_f64()).fold(None, |a: Option<f64>, x| Some(a.map_or(x, |a| a.max(x))));
    (head, end)
}

/// 1234567 as "1 234 567" (thin space), for both languages
pub fn thousands(n: u64) -> String {
    let t = n.to_string();
    let mut o = String::new();
    for (i, c) in t.chars().enumerate() {
        if i > 0 && (t.len() - i).is_multiple_of(3) {
            o.push('\u{202f}');
        }
        o.push(c);
    }
    o
}

/// read PREFIX.json and check that it is a call-wgs result
pub fn load(prefix: &str) -> Result<(Vec<u8>, Value), String> {
    let raw = std::fs::read(format!("{prefix}.json")).map_err(|e| format!("{prefix}.json: {e}"))?;
    let rep: Value = serde_json::from_slice(&raw).map_err(|e| format!("{prefix}.json: {e}"))?;
    if ![crate::stats::SCHEMA, crate::sv::SCHEMA, crate::cnv::SCHEMA].iter().any(|s| rep["schema"] == *s) {
        return Err(format!("{prefix}.json is not a call-wgs result"));
    }
    Ok((raw, rep))
}

/// the report part from the result `PREFIX.json` (read from `prefix`)
pub fn build(prefix: &str) -> Result<Value, String> {
    let (raw, rep) = load(prefix)?;
    let empty = vec![];
    let file = std::path::Path::new(&format!("{prefix}.json")).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let (head_log, runtime) = log_info(prefix);
    let k = |key: &str| tx(key, json!({}));
    let head = json!({
        "title": k("title"),
        "tool": "call-wgs", "version": rep["version"], "commit": rep["commit"],
        "sample": rep["sample"],
        "inputs": head_log.as_ref().map(|h| h["inputs"].clone()).unwrap_or(json!([])),
        "assembly": rep["reference"]["build"],
        "data": [{"name": rep["reference"]["name"], "version": rep["reference"]["build"]}],
        "runtime_s": runtime.map(|t| (t * 10.0).round() / 10.0),
        "result": {"file": file, "schema": rep["schema"], "crc32": crc(&raw)},
        "notice": k("ruo"),
    });
    let (sv, cnv) = (rep["schema"] == crate::sv::SCHEMA, rep["schema"] == crate::cnv::SCHEMA);
    if sv || cnv {
        let (fields, ftl) = if sv { (crate::svreport::fields(&rep, &file), crate::svreport::ftl as fn(bool) -> String) } else { (crate::cnvreport::fields(&rep, &file), crate::cnvreport::ftl as fn(bool) -> String) };
        let mut part = Map::new();
        part.insert("schema".into(), json!(SCHEMA));
        part.insert("head".into(), head);
        part.extend(fields.into_iter().map(|(k, v)| (k.to_string(), v)));
        part.insert("messages".into(), json!({"de": ftl(true), "en": ftl(false)}));
        return Ok(sealed(part));
    }
    let num = |v: &Value| thousands(u(v));
    let enough = u(&rep["snv"]["n"]) >= MIN_SNV;
    let src = |p: &str| json!({"file": file, "path": p});
    let mut findings = vec![json!({"id": "variants", "text": tx("f-variants", json!({"snv": num(&rep["snv"]["n"]), "indel": num(&rep["indel"]["n"]), "filtered": num(&rep["filtered"])})), "certainty": {"level": "certain"}, "source": src("snv")})];
    if rep["unsure"].is_object() {
        findings.push(json!({"id": "unsure", "text": tx("f-unsure", json!({"snv": num(&rep["unsure"]["snv"]), "indel": num(&rep["unsure"]["indel"])})), "certainty": {"level": "partial"}, "source": src("unsure")}));
    }
    if let Some(d) = rep["depth"].as_f64() {
        findings.push(json!({"id": "depth", "text": tx("f-depth", json!({"v": d})), "certainty": {"level": "certain"}, "source": src("depth")}));
    }
    let low = &rep["low_depth"];
    if u(&low["bases"]) > 0 {
        findings.push(json!({"id": "low_depth", "text": tx("f-low", json!({"pct": low["percent"], "n": num(&low["bases"]), "below": low["below"], "bed": low["bed"]})), "certainty": {"level": "certain"}, "source": src("low_depth")}));
    }
    for (id, key, path) in [("ts_tv", "f-tstv", "ts_tv"), ("het_hom", "f-hethom", "het_hom")] {
        if rep[path].is_number() {
            findings.push(json!({"id": id, "text": tx(key, json!({"v": rep[path]})), "certainty": {"level": if enough { "certain" } else { "partial" }}, "source": src(path)}));
        }
    }
    let sex = s(&rep["sex"]["call"]);
    if sex != "not_determined" {
        findings.push(json!({"id": "sex", "text": tx(&format!("f-sex-{sex}"), json!({"x": rep["sex"]["x_ratio"], "y": rep["sex"]["y_ratio"]})), "certainty": {"level": if sex == "unclear" { "none" } else { "certain" }}, "source": src("sex")}));
    }

    let col = |ks: &[&str]| ks.iter().map(|x| k(x)).collect::<Vec<_>>();
    let kinds: Vec<Value> = [("k-snv", "snv"), ("k-ins", "insertion"), ("k-del", "deletion"), ("k-other", "other")].iter().map(|(t, p)| json!([k(t), rep[p]["n"], rep[p]["het"], rep[p]["hom"]])).collect();
    let contigs: Vec<Value> = rep["contigs"].as_array().unwrap_or(&empty).iter().map(|c| json!([c["contig"], c["depth"], c["snv"], c["indel"], c["het"], c["hom"]])).collect();
    let mut results = vec![
        json!({"id": "kinds", "kind": "table", "title": k("t-kinds"), "columns": col(&["col-kind", "col-n", "col-het", "col-hom"]), "rows": kinds}),
        json!({"id": "contigs", "kind": "table", "title": k("t-contigs"), "columns": col(&["col-contig", "col-depth", "k-snv", "col-indel", "col-het", "col-hom"]), "rows": contigs}),
    ];
    let filters: Vec<Value> = rep["filters"].as_object().into_iter().flatten().map(|(f, n)| json!([f, n, k(&if ["ML", "QD", "FS", "Strand"].contains(&f.as_str()) { format!("w-{f}") } else { "w-other".into() })])).collect();
    if !filters.is_empty() {
        results.push(json!({"id": "filters", "kind": "table", "title": k("t-filters"), "columns": col(&["col-filter", "col-n", "col-why"]), "rows": filters}));
    }
    let lens = rep["indel_lengths"].as_array().unwrap_or(&empty);
    let af = rep["het_snv_allele_fraction"]["counts"].as_array().unwrap_or(&empty);
    results.push(json!({"id": "indel_lengths", "kind": "chart", "title": k("c-lengths"), "chart": {"type": "bar", "x": {"label": k("ax-len"), "values": lens.iter().map(|x| x[0].clone()).collect::<Vec<_>>()}, "y": {"label": k("ax-n"), "values": lens.iter().map(|x| x[1].clone()).collect::<Vec<_>>()}}}));
    results.push(json!({"id": "allele_fraction", "kind": "chart", "title": k("c-af"), "chart": {"type": "bar", "x": {"label": k("ax-af"), "values": (0..af.len()).map(|i| (i as f64 + 0.5) / af.len() as f64).map(|x| (x * 1000.0).round() / 1000.0).collect::<Vec<_>>()}, "y": {"label": k("ax-n"), "values": af}}}));

    let depth = rep["depth"].as_f64();
    let low = depth.is_some_and(|d| d < MIN_DEPTH);
    let mut quality = vec![json!({"id": "depth", "label": k("q-depth"), "value": rep["depth"], "ok": depth.map(|d| d >= MIN_DEPTH), "requirement": k("q-depth-req")})];
    // regions or few variants: the values are shown, but the whole-genome ranges do not apply
    let whole = rep["regions"] == "all chromosomes" && enough;
    quality.push(json!({"id": "ts_tv", "label": k("q-tstv"), "value": rep["ts_tv"], "ok": if whole { rep["ts_tv"].as_f64().map(|v| (1.9..=2.2).contains(&v)) } else { None }, "requirement": k("q-tstv-req")}));
    if sex != "not_determined" {
        quality.push(json!({"id": "sex", "label": k("q-sex"), "value": sex, "ok": sex != "unclear", "requirement": k("q-sex-req")}));
    }
    let all_ok = quality.iter().all(|q| q["ok"].as_bool() != Some(false));
    // outside the checked range nothing that follows from the calls counts as certain
    if !all_ok {
        for f in findings.iter_mut().filter(|f| ["variants", "ts_tv", "het_hom"].contains(&f["id"].as_str().unwrap_or(""))) {
            f["certainty"]["level"] = json!("partial");
        }
    }
    let mut validation: Vec<Value> = VALIDATION
        .iter()
        .map(|v| json!({"id": v.sample, "text": tx(if v.unseen { "val-unseen" } else { "val" }, json!({"sample": v.sample, "snv": v.snv.0, "snv_gatk": v.snv.1, "indel": v.indel.0, "indel_gatk": v.indel.1})), "source": v.source()}))
        .collect();
    validation.push(json!({"id": "sure", "text": tx("val-sure", json!({"snv_fp": SURE[0].0, "snv_n": thousands(SURE[0].1), "indel_fp": SURE[1].0, "indel_n": thousands(SURE[1].1)})), "source": VALIDATION[0].source()}));
    let mut limits: Vec<Value> = ["limit-regions", "limit-size", "limit-sexchr"].iter().map(|x| json!({"text": k(x), "sample": false})).collect();
    if low {
        limits.push(json!({"text": k("limit-low-depth"), "sample": true}));
    }
    if !["GRCh38", "GRCh37"].contains(&s(&rep["reference"]["build"]).as_str()) {
        limits.push(json!({"text": k("limit-build"), "sample": true}));
    }
    let refs = json!([
        {"id": "call-wgs", "apa": format!("Jungwirth, P. (2026). call-wgs: small variants from whole-genome sequencing (Version {}) [Computer software].", s(&rep["version"])), "url": REPO},
        {"id": "gatk", "apa": "Poplin, R., Ruano-Rubio, V., DePristo, M. A., et al. (2018). Scaling accurate genetic variant discovery to tens of thousands of samples. bioRxiv, 201178.", "doi": "10.1101/201178"},
        {"id": "giab", "apa": "Wagner, J., Olson, N. D., Harris, L., et al. (2022). Benchmarking challenging small variants with linked and long reads. Cell Genomics, 2(5), 100128.", "doi": "10.1016/j.xgen.2022.100128"},
        {"id": "kg", "apa": "The 1000 Genomes Project Consortium. (2015). A global reference for human genetic variation. Nature, 526, 68–74.", "doi": "10.1038/nature15393"},
    ]);
    let mut part = Map::new();
    part.insert("schema".into(), json!(SCHEMA));
    part.insert("head".into(), head);
    part.insert("findings".into(), json!(findings));
    part.insert("results".into(), json!(results));
    part.insert("quality".into(), json!({"ok": all_ok, "items": quality}));
    part.insert("meaning".into(), json!([k("m-count"), k("m-hethom")]));
    part.insert("method".into(), json!({"text": k("method-text"), "paper": {"text": tx("method-paper", json!({"link": REPO})), "url": REPO}}));
    part.insert("validation".into(), json!(validation));
    part.insert("limits".into(), json!(limits));
    part.insert("references".into(), refs);
    part.insert("messages".into(), json!({"de": ftl(true), "en": ftl(false)}));
    Ok(sealed(part))
}

/// the part with its checksum
fn sealed(mut part: Map<String, Value>) -> Value {
    let body = serde_json::to_string(&Value::Object(part.clone())).unwrap();
    part.insert("checksum".into(), json!({"algorithm": "crc32", "scope": "the part as compact JSON without this field", "value": crc(body.as_bytes())}));
    Value::Object(part)
}

/// write `PREFIX.report.json`
pub fn write(prefix: &str) -> Result<String, String> {
    let part = build(prefix)?;
    let out = format!("{prefix}.report.json");
    std::fs::write(&out, serde_json::to_string_pretty(&part).unwrap() + "\n").map_err(|e| format!("{out}: {e}"))?;
    Ok(out)
}

fn cell(v: &Value, r: &dyn Fn(&Value) -> String) -> String {
    if v.is_object() {
        r(v)
    } else if v.is_null() {
        "-".into()
    } else {
        v.as_str().map(|s| s.to_string()).unwrap_or_else(|| v.to_string())
    }
}

/// the part as plain text in one language (what a report shows, without layout)
pub fn text(part: &Value, de: bool) -> String {
    let m = s(&part["messages"][if de { "de" } else { "en" }]);
    let r = |t: &Value| resolve(&m, t);
    let h = &part["head"];
    let mut o = format!("{} · {} · call-wgs {} ({})\n{}\n", r(&h["title"]), s(&h["sample"]), s(&h["version"]), s(&h["commit"]), r(&h["notice"]));
    let empty = vec![];
    let list = |v: &Value| v.as_array().unwrap_or(&empty).clone();
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-findings"}))));
    for f in list(&part["findings"]) {
        o.push_str(&format!("- {}\n", r(&f["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-results"}))));
    for x in list(&part["results"]) {
        match x["kind"].as_str() {
            Some("table") => {
                o.push_str(&format!("{}\n  {}\n", r(&x["title"]), list(&x["columns"]).iter().map(&r).collect::<Vec<_>>().join(" | ")));
                for row in list(&x["rows"]) {
                    o.push_str(&format!("  {}\n", list(&row).iter().map(|v| cell(v, &r)).collect::<Vec<_>>().join(" | ")));
                }
            }
            Some("chart") => o.push_str(&format!("{}: {}\n", r(&x["title"]), list(&x["chart"]["x"]["values"]).iter().map(|v| v.to_string()).collect::<Vec<_>>().join(" / "))),
            _ => {}
        }
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-quality"}))));
    for q in list(&part["quality"]["items"]) {
        let mark = match q["ok"].as_bool() { Some(true) => "ok", Some(false) => "!!", None => "  " };
        o.push_str(&format!("{mark} {}: {} ({})\n", r(&q["label"]), cell(&q["value"], &r), r(&q["requirement"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-meaning"}))));
    for x in list(&part["meaning"]) {
        o.push_str(&format!("- {}\n", r(&x)));
    }
    o.push_str(&format!("\n{}\n{}\n{}\n", r(&json!({"key": "sec-method"})), r(&part["method"]["text"]), r(&part["method"]["paper"]["text"])));
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-validation"}))));
    for v in list(&part["validation"]) {
        o.push_str(&format!("- {}\n", r(&v["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-limits"}))));
    for l in list(&part["limits"]) {
        o.push_str(&format!("- {}\n", r(&l["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-references"}))));
    for x in list(&part["references"]) {
        let link = x["doi"].as_str().map(|d| format!("https://doi.org/{d}")).unwrap_or_else(|| s(&x["url"]));
        o.push_str(&format!("- {} {link}\n", s(&x["apa"])));
    }
    o
}

/// `call-wgs report PREFIX.json [--text de|en]`
pub fn run(a: &[String]) {
    let Some(j) = a.first() else { crate::errors::fail("CW-E001", "usage: call-wgs report PREFIX.json [--text de|en]") };
    let prefix = j.strip_suffix(".json").unwrap_or(j);
    if !std::path::Path::new(&format!("{prefix}.json")).is_file() {
        crate::errors::fail("CW-E021", &format!("{prefix}.json not found"));
    }
    let out = write(prefix).unwrap_or_else(|e| if e.contains("not an call-wgs") || e.contains(".json:") { crate::errors::fail("CW-E021", &e) } else { crate::errors::fail("CW-E020", &e) });
    match a.iter().position(|x| x == "--text") {
        Some(i) => {
            let part: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
            print!("{}", text(&part, a.get(i + 1).is_some_and(|l| l == "de")));
        }
        None => eprintln!("[report] wrote {out}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vars(s: &str) -> Vec<String> {
        let mut v: Vec<String> = s.match_indices("{ $").map(|(i, _)| s[i + 3..].split(' ').next().unwrap().to_string()).collect();
        v.sort();
        v
    }

    /// both languages have every message with the same arguments
    #[test]
    fn messages_complete() {
        let mut seen = std::collections::HashSet::new();
        for (k, d, e) in MSG {
            assert!(seen.insert(*k), "{k} twice");
            assert_eq!(vars(d), vars(e), "{k}: arguments differ between German and English");
        }
    }

    /// the errors shown are those of validation/results, also in the README
    #[test]
    fn validation_numbers() {
        let root = env!("CARGO_MANIFEST_DIR");
        let readme = std::fs::read_to_string(format!("{root}/README.md")).unwrap();
        let get = |t: &str, tool: &str, sample: &str, kind: &str| -> u64 {
            let l = t.lines().map(|l| l.split('\t').collect::<Vec<_>>()).find(|f| f[0] == tool && f[1] == sample && f[2] == kind).unwrap();
            l[4].parse::<u64>().unwrap() + l[5].parse::<u64>().unwrap()
        };
        for v in &VALIDATION {
            let t = &std::fs::read_to_string(format!("{root}/{}", v.source())).unwrap();
            assert_eq!(v.snv, (get(t, "call-wgs", v.sample, "SNV"), get(t, "gatk-hc", v.sample, "SNV")), "{}", v.sample);
            assert_eq!(v.indel, (get(t, "call-wgs", v.sample, "INDEL"), get(t, "gatk-hc", v.sample, "INDEL")), "{}", v.sample);
            let want = format!("| {} | {} | {} | {} | {} |", v.sample, v.snv.0, v.snv.1, v.indel.0, v.indel.1);
            assert!(readme.contains(&want), "README lacks {want}");
        }
        let t = std::fs::read_to_string(format!("{root}/{}", VALIDATION[0].source())).unwrap();
        for (kind, want) in ["SNV", "INDEL"].iter().zip(SURE) {
            let (mut fp, mut n) = (0, 0);
            for f in t.lines().map(|l| l.split('\t').collect::<Vec<_>>()).filter(|f| f[0] == "call-wgs-sure" && f[2] == *kind) {
                fp += f[5].parse::<u64>().unwrap();
                n += f[3].parse::<u64>().unwrap() + f[5].parse::<u64>().unwrap();
            }
            assert_eq!((fp, n), want, "{kind}");
            assert!(readme.contains(&format!("| {fp} of {n} |")), "README lacks {fp} of {n}");
        }
    }

    /// a part from a small result: every key resolves in both languages, the checksum holds
    #[test]
    fn part_from_result() {
        let dir = std::env::temp_dir().join(format!("callwgs-report-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("S1").to_string_lossy().into_owned();
        for (sex, build, filter) in [("XY", "GRCh38", "ML"), ("XX", "unknown", "QD"), ("unclear", "GRCh37", "LowQual"), ("XX", "GRCh38", "Strand")] {
            let mut rep = crate::stats::Stats::new(&[("chr1".into(), 0, 10)]).json();
            let o = rep.as_object_mut().unwrap();
            for (k, v) in [("schema", json!(crate::stats::SCHEMA)), ("version", json!("9")), ("sample", json!("S1")), ("reference", json!({"name": "r.fa", "build": build})), ("regions", json!("all chromosomes")), ("depth", json!(12.0)), ("ts_tv", json!(2.05)), ("filters", json!({filter: 3})), ("sex", json!({"call": sex, "x_ratio": 0.5, "y_ratio": 0.5}))] {
                o.insert(k.into(), v);
            }
            std::fs::write(format!("{p}.json"), rep.to_string()).unwrap();
            let part = build_ok(&p);
            assert_eq!(part["quality"]["ok"], false);
            assert_eq!(part["findings"][0]["certainty"]["level"], "partial");
            let mut body = part.clone();
            let sum = body.as_object_mut().unwrap().remove("checksum").unwrap();
            assert_eq!(sum["value"], crc(serde_json::to_string(&body).unwrap().as_bytes()));
            let keys: Vec<&str> = MSG.iter().map(|m| m.0).collect();
            check(&body, &keys);
            for de in [true, false] {
                assert!(!text(&part, de).contains("{ $"));
            }
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    fn build_ok(p: &str) -> Value {
        build(p).unwrap()
    }

    fn check(v: &Value, keys: &[&str]) {
        match v {
            Value::Object(m) => {
                if let Some(k) = m.get("key").and_then(|k| k.as_str()) {
                    assert!(keys.contains(&k), "no message {k}");
                }
                m.values().for_each(|x| check(x, keys));
            }
            Value::Array(a) => a.iter().for_each(|x| check(x, keys)),
            _ => {}
        }
    }
}
