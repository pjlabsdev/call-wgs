//! call-wgs-validate: measurement and model training for call-wgs.
//!
//!   call-wgs-validate count --ga4gh output.vcf.gz --bed BED --tool NAME --sample NAME
//!       true positives, false negatives and false positives by type from the ga4gh output of rtg
//!       vcfeval, as TSV lines: tool, sample, type, TP, FN, FP, recall, precision, F1
//!   call-wgs-validate sv-count --tool NAME --group NAME --bench DIR[,DIR]
//!       sums of truvari bench results (summary.json of each folder), as a TSV line: tool, group,
//!       TP (truth), FP, FN, TP (calls), calls with the right genotype, precision, recall, F1
//!   call-wgs-validate sv-open --tool NAME --group NAME --truth VCF --bed BED --calls VCF[,VCF]
//!       insertions written as <INS> with both ends only (also those of Manta), which truvari skips, against the truth by
//!       place, as a TSV line: tool, group, found, false, found with the right genotype
//!   call-wgs-validate cnv-count --tool NAME --truth VCF --bed BED --calls VCF [--min 5000] [--contigs A,B] [--list]
//!       large deletions and duplications against the truth by overlap of half of both, as TSV lines:
//!       tool, kind, found, false, missed
//!   call-wgs-validate label --calls FEAT.vcf --tp-squash TP.vcf.gz --fp-squash FP.vcf.gz --tp-gt TP.vcf.gz --out TABLE.tsv
//!       one row per written record of a CALLWGS_FEATURES=1 run: position, alleles, called GT,
//!       label "allele real" (in the vcfeval --squash-ploidy true positives), label "GT right"
//!       (in the plain vcfeval true positives), then the features
//!   call-wgs-validate train --table A.tsv[,B.tsv] --target real|gt --out MODEL.txt
//!   call-wgs-validate merge --models A.txt,B.txt --out MODEL.txt
//!       one model whose log-odds are the mean of those of the given ones
//!   call-wgs-validate score --table A.tsv --model MODEL.txt --target real|gt

#[path = "../gbdt.rs"]
#[allow(dead_code)]
mod gbdt;

use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead, Write};

fn arg(args: &[String], k: &str) -> Option<String> {
    args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).cloned()
}

fn need(args: &[String], k: &str) -> io::Result<String> {
    arg(args, k).ok_or_else(|| io::Error::other(format!("{k} missing")))
}

/// VCF records (text or BGZF) as split lines
fn records(path: &str) -> io::Result<Vec<Vec<String>>> {
    let mut r = gc_io::vcf::Reader::open(path, 2)?;
    let mut line = vec![];
    let mut out = vec![];
    while r.read_line(&mut line)? {
        if line.first() == Some(&b'#') {
            continue;
        }
        out.push(String::from_utf8_lossy(&line).split('\t').map(str::to_string).collect());
    }
    Ok(out)
}

fn keys(path: &str) -> io::Result<HashSet<(String, String, String, String)>> {
    Ok(records(path)?.into_iter().map(|f| (f[0].clone(), f[1].clone(), f[3].clone(), f[4].clone())).collect())
}

/// regions by contig, sorted (they do not overlap in a benchmark BED)
type Regions = HashMap<String, Vec<(u64, u64)>>;

fn regions(path: &str) -> io::Result<Regions> {
    let mut m = Regions::new();
    for l in std::fs::read_to_string(path)?.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if let (Some(c), Some(Ok(a)), Some(Ok(b))) = (f.first(), f.get(1).map(|x| x.parse()), f.get(2).map(|x| x.trim().parse())) {
            m.entry(c.to_string()).or_default().push((a, b));
        }
    }
    m.values_mut().for_each(|v| v.sort());
    Ok(m)
}

/// does contig:start-end (0-based, half-open) touch a region?
fn touches(bed: &Regions, contig: &str, start: u64, end: u64) -> bool {
    bed.get(contig).is_some_and(|v| {
        let i = v.partition_point(|r| r.1 <= start);
        v.get(i).is_some_and(|r| r.0 < end)
    })
}

#[derive(Default, Clone, Copy)]
struct Count {
    tp: u64,
    fn_: u64,
    qtp: u64,
    fp: u64,
}

/// [SNV, INDEL] of a ga4gh VCF: column 10 is the truth, 11 the calls; recall counts truth records,
/// precision call records. A record is an SNV when every allele of its genotype has one base.
/// Only records that touch a region of `bed` count: vcfeval also marks calls outside of its
/// evaluation regions as false when the truth has a record there (not a confident one) with another
/// genotype. In HG003 chr20 these were 52 of 139 false ones.
fn count_ga4gh(recs: &[Vec<String>], bed: &Regions) -> [Count; 2] {
    let mut c = [Count::default(); 2];
    for f in recs {
        let p: u64 = f[1].parse().unwrap_or(0);
        if !touches(bed, &f[0], p.saturating_sub(1), p.saturating_sub(1) + f[3].len() as u64) {
            continue;
        }
        let key: Vec<&str> = f[8].split(':').collect();
        for (col, truth) in [(9, true), (10, false)] {
            let v: Vec<&str> = f[col].split(':').collect();
            let get = |k: &str| key.iter().position(|x| *x == k).and_then(|i| v.get(i)).copied().unwrap_or(".");
            let al: Vec<&str> = std::iter::once(f[3].as_str()).chain(f[4].split(',')).collect();
            let mut used = get("GT").split(['/', '|']).filter_map(|x| x.parse::<usize>().ok()).filter(|g| *g > 0).filter_map(|g| al.get(g)).peekable();
            let snv = used.peek().is_some() && f[3].len() == 1 && used.all(|a| a.len() == 1);
            let k = &mut c[!snv as usize];
            match (get("BD"), truth) {
                ("TP", true) => k.tp += 1,
                ("FN", true) => k.fn_ += 1,
                ("TP", false) => k.qtp += 1,
                ("FP", false) => k.fp += 1,
                _ => {}
            }
        }
    }
    c
}

fn count(args: &[String]) -> io::Result<()> {
    let (tool, sample) = (need(args, "--tool")?, need(args, "--sample")?);
    let bed = regions(&need(args, "--bed")?)?;
    for (t, k) in ["SNV", "INDEL"].iter().zip(count_ga4gh(&records(&need(args, "--ga4gh")?)?, &bed)) {
        let r = k.tp as f64 / (k.tp + k.fn_).max(1) as f64;
        let p = k.qtp as f64 / (k.qtp + k.fp).max(1) as f64;
        println!("{tool}\t{sample}\t{t}\t{}\t{}\t{}\t{r:.4}\t{p:.4}\t{:.4}", k.tp, k.fn_, k.fp, 2.0 * r * p / (r + p).max(1e-9));
    }
    Ok(())
}

fn label(args: &[String]) -> io::Result<()> {
    let calls = records(&need(args, "--calls")?)?;
    let sq = keys(&need(args, "--tp-squash")?)?;
    let gt = keys(&need(args, "--tp-gt")?)?;
    // records in neither the true nor the false positives of the squashed run lie outside the
    // benchmark regions and get no label
    let fp = keys(&need(args, "--fp-squash")?)?;
    let mut out = io::BufWriter::new(std::fs::File::create(need(args, "--out")?)?);
    writeln!(out, "chrom\tpos\tref\talt\tfilter\tgt\treal\tgt_ok\tfeatures")?;
    for f in calls {
        let Some(ft) = f[7].split(';').find_map(|x| x.strip_prefix("FT=")) else { continue };
        let k = (f[0].clone(), f[1].clone(), f[3].clone(), f[4].clone());
        if !sq.contains(&k) && !fp.contains(&k) {
            continue;
        }
        let g = f[9].split(':').next().unwrap_or(".");
        writeln!(out, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", f[0], f[1], f[3], f[4], f[6], g, sq.contains(&k) as u8, gt.contains(&k) as u8, ft)?;
    }
    Ok(())
}

fn sv_count(args: &[String]) -> io::Result<()> {
    let mut n = [0u64; 5];
    for d in need(args, "--bench")?.split(',') {
        let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(format!("{d}/summary.json"))?)?;
        for (x, k) in n.iter_mut().zip(["TP-base", "FP", "FN", "TP-comp", "TP-comp_TP-gt"]) {
            *x += j[k].as_u64().ok_or_else(|| io::Error::other(format!("{d}/summary.json: {k} missing")))?;
        }
    }
    let (r, p) = (n[0] as f64 / (n[0] + n[2]) as f64, n[3] as f64 / (n[3] + n[1]) as f64);
    println!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{p:.4}\t{r:.4}\t{:.4}", need(args, "--tool")?, need(args, "--group")?, n[0], n[1], n[2], n[3], n[4], 2.0 * p * r / (p + r));
    Ok(())
}

/// an insertion of the truth: contig, position, length, haplotypes
type Inserted = (String, u64, u64, String);

/// Whether a record with the ends of an insertion only lies within 50 bases of an insertion of the
/// truth of 100 bases or more that is not shorter than the known bases of either end (20 % tolerance),
/// and whether the genotype is right: homozygous when both haplotypes have one, however alike.
fn open_match(truth: &[Inserted], contig: &str, pos: u64, known: u64, gt: &str) -> Option<bool> {
    let m: Vec<&str> = truth.iter().filter(|t| t.0 == contig && t.1.abs_diff(pos) <= 50 && t.2 >= 100 && t.2 * 5 >= known * 4).map(|t| t.3.as_str()).collect();
    let hom = m.iter().any(|g| *g == "1|1" || *g == "1/1") || m.contains(&"0|1") && m.contains(&"1|0");
    (!m.is_empty()).then_some((gt == "1/1") == hom)
}

/// `sv-open`: see the head of this file; calls count when FILTER is PASS and they start in the regions
fn sv_open(args: &[String]) -> io::Result<()> {
    let bad = |l: &str| io::Error::other(format!("cannot read: {}", &l[..l.len().min(100)]));
    let bed = regions(&need(args, "--bed")?)?;
    let mut truth: Vec<Inserted> = vec![];
    for r in records(&need(args, "--truth")?)? {
        if r[4].len() > r[3].len() {
            truth.push((r[0].clone(), r[1].parse().map_err(|_| bad(&r[1]))?, (r[4].len() - r[3].len()) as u64, r[9].split(':').next().unwrap_or("").to_string()));
        }
    }
    let mut n = [0u64; 3];
    for p in need(args, "--calls")?.split(',') {
        for r in records(p)? {
            let pos: u64 = r[1].parse().map_err(|_| bad(&r[1]))?;
            if r[4] != "<INS>" || r[6] != "PASS" || !touches(&bed, &r[0], pos, pos + 1) {
                continue;
            }
            let known = r[7].split(';').filter(|x| ["LEFTSEQ=", "RIGHTSEQ=", "LEFT_SVINSSEQ=", "RIGHT_SVINSSEQ="].iter().any(|p| x.starts_with(p))).filter_map(|x| x.split_once('=').map(|x| x.1)).map(|s| s.len() as u64).max().unwrap_or(0);
            match open_match(&truth, &r[0], pos, known, r[9].split(':').next().unwrap_or("")) {
                Some(gt) => {
                    n[0] += 1;
                    n[2] += gt as u64;
                }
                None => n[1] += 1,
            }
        }
    }
    println!("{}\t{}\t{}\t{}\t{}", need(args, "--tool")?, need(args, "--group")?, n[0], n[1], n[2]);
    Ok(())
}

struct Row {
    filter: String,
    real: bool,
    gt_ok: bool,
    x: Vec<f32>,
}

/// a large deletion or duplication
struct Event {
    contig: String,
    start: u64,
    end: u64,
    del: bool,
}

/// both cover at least this fraction of the other
fn overlap(a: (u64, u64), b: (u64, u64), f: f64) -> bool {
    let o = a.1.min(b.1).saturating_sub(a.0.max(b.0)) as f64;
    o >= f * (a.1 - a.0) as f64 && o >= f * (b.1 - b.0) as f64
}

/// `cnv-count`: large deletions and duplications of a VCF against the sequence-resolved truth, by
/// overlap of half of both. Duplications of the truth are insertions of sequence that exists next
/// to them; the copied stretch may lie on either side. Counted are events of `--min` bases or more
/// that lie to four fifths in the benchmark regions; smaller truth from half of that explains calls.
/// Alleles of both haplotypes at one place are one event.
fn cnv_count(args: &[String]) -> io::Result<()> {
    let bad = |l: &str| io::Error::other(format!("cannot read: {}", &l[..l.len().min(100)]));
    let min: u64 = arg(args, "--min").map_or(Ok(5000), |m| m.parse()).map_err(io::Error::other)?;
    let only: Option<HashSet<String>> = arg(args, "--contigs").map(|c| c.split(',').map(String::from).collect());
    let mut bed: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    for l in std::fs::read_to_string(need(args, "--bed")?)?.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (Some(Ok(s)), Some(Ok(e))) = (f.get(1).map(|x| x.parse()), f.get(2).map(|x| x.parse())) else { return Err(bad(l)) };
        if only.as_ref().is_none_or(|o| o.contains(f[0])) {
            bed.entry(f[0].to_string()).or_default().push((s, e));
        }
    }
    let inside = |c: &str, s: u64, e: u64| bed.get(c).map_or(0, |v| v.iter().map(|b| b.1.min(e).saturating_sub(b.0.max(s))).sum::<u64>()) as f64 >= 0.8 * (e - s) as f64;
    // truth: a duplication as both stretches it may copy
    let mut truth: Vec<(Event, Option<(u64, u64)>)> = vec![];
    for r in records(&need(args, "--truth")?)? {
        let pos: u64 = r[1].parse().map_err(|_| bad(&r[1]))?;
        let len = r[4].len().abs_diff(r[3].len()) as u64;
        let del = r[3].len() > r[4].len();
        if len < min / 2 || !(del || r[7].starts_with("REPTYPE=DUP")) {
            continue;
        }
        let (e, other) = (Event { contig: r[0].clone(), start: pos, end: pos + len, del }, (!del).then(|| (pos.saturating_sub(len), pos)));
        if !inside(&e.contig, pos, if del { e.end } else { pos + 1 }) || truth.iter().any(|t| t.0.contig == e.contig && t.0.del == del && overlap((t.0.start, t.0.end), (e.start, e.end), 0.8)) {
            continue;
        }
        truth.push((e, other));
    }
    let mut calls: Vec<Event> = vec![];
    for r in records(&need(args, "--calls")?)? {
        let start: u64 = r[1].parse().map_err(|_| bad(&r[1]))?;
        let info = |k: &str| r[7].split(';').find_map(|x| x.strip_prefix(k));
        let kind = info("SVTYPE=").unwrap_or("");
        let symbolic = r[4].starts_with('<');
        if !(r[6] == "PASS" || r[6] == ".") || !(kind == "DEL" || kind.starts_with("DUP")) || (!symbolic && kind != "DEL") {
            continue;
        }
        let end = info("END=").and_then(|e| e.parse().ok()).unwrap_or(start + r[3].len() as u64 - 1);
        if end >= start + min && inside(&r[0], start, end) {
            calls.push(Event { contig: r[0].clone(), start, end, del: kind == "DEL" });
        }
    }
    let hit = |t: &(Event, Option<(u64, u64)>), c: &Event| t.0.contig == c.contig && t.0.del == c.del && (overlap((t.0.start, t.0.end), (c.start, c.end), 0.5) || t.1.is_some_and(|o| overlap(o, (c.start, c.end), 0.5)));
    let list = args.iter().any(|a| a == "--list");
    for del in [true, false] {
        let (mut tp, mut miss, mut fp) = (0, 0, 0);
        for t in truth.iter().filter(|t| t.0.del == del && t.0.end - t.0.start >= min) {
            let found = calls.iter().any(|c| hit(t, c));
            if found { tp += 1 } else { miss += 1 }
            if list {
                println!("{}\t{}\t{}\t{}\t{}", if found { "found" } else { "missed" }, t.0.contig, t.0.start, t.0.end, t.0.end - t.0.start);
            }
        }
        for c in calls.iter().filter(|c| c.del == del && !truth.iter().any(|t| hit(t, c))) {
            fp += 1;
            if list {
                println!("false\t{}\t{}\t{}\t{}", c.contig, c.start, c.end, c.end - c.start);
            }
        }
        println!("{}\t{}\t{tp}\t{fp}\t{miss}", need(args, "--tool")?, if del { "deletion" } else { "duplication" });
    }
    Ok(())
}

fn table(paths: &str) -> io::Result<Vec<Row>> {
    let mut rows = vec![];
    for p in paths.split(',') {
        for (i, l) in io::BufReader::new(std::fs::File::open(p)?).lines().enumerate() {
            let l = l?;
            if i == 0 {
                continue;
            }
            let f: Vec<&str> = l.split('\t').collect();
            rows.push(Row { filter: f[4].into(), real: f[6] == "1", gt_ok: f[7] == "1", x: f[8].split(',').map(|v| v.parse().unwrap_or(f32::NAN)).collect() });
        }
    }
    Ok(rows)
}

/// rows and labels of a target: "real" = allele real, over all rows; "gt" = genotype right, over
/// the rows whose allele is real
fn target(rows: &[Row], t: &str) -> (Vec<Vec<f32>>, Vec<f32>) {
    match t {
        "gt" => rows.iter().filter(|r| r.real).map(|r| (r.x.clone(), r.gt_ok as u8 as f32)).unzip(),
        _ => rows.iter().map(|r| (r.x.clone(), r.real as u8 as f32)).unzip(),
    }
}

fn merge(args: &[String]) -> io::Result<()> {
    let mut models = vec![];
    for p in need(args, "--models")?.split(',') {
        models.push(gbdt::Model::from_text(&std::fs::read_to_string(p)?).map_err(|e| io::Error::other(format!("{p}: {e}")))?);
    }
    std::fs::write(need(args, "--out")?, gbdt::mean(&models).to_text())
}

fn train(args: &[String]) -> io::Result<()> {
    let rows = table(&need(args, "--table")?)?;
    let t = need(args, "--target")?;
    let (x, y) = target(&rows, &t);
    let w = vec![1.0; y.len()];
    let trees: usize = arg(args, "--trees").and_then(|v| v.parse().ok()).unwrap_or(gbdt::DEFAULT.trees);
    let depth: usize = arg(args, "--depth").and_then(|v| v.parse().ok()).unwrap_or(gbdt::DEFAULT.depth);
    let m = gbdt::train(&x, &y, &w, &gbdt::Settings { trees, depth, ..gbdt::DEFAULT });
    std::fs::write(need(args, "--out")?, m.to_text())?;
    eprintln!("call-wgs-validate: {} Zeilen, {} positiv, {} Bäume", y.len(), y.iter().filter(|&&v| v > 0.5).count(), m.trees.len());
    Ok(())
}

fn score(args: &[String]) -> io::Result<()> {
    let rows = table(&need(args, "--table")?)?;
    let t = need(args, "--target")?;
    let m = gbdt::Model::from_text(&std::fs::read_to_string(need(args, "--model")?)?).map_err(io::Error::other)?;
    let (x, y) = target(&rows, &t);
    println!("Schwelle\tpositiv_behalten\tnegativ_behalten\tfehler");
    for thr in [0.1f32, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9] {
        let (mut tp, mut fp, mut err) = (0, 0, 0);
        for (xi, &yi) in x.iter().zip(&y) {
            let keep = m.prob(xi) >= thr;
            if keep && yi > 0.5 {
                tp += 1;
            }
            if keep && yi < 0.5 {
                fp += 1;
            }
            if keep != (yi > 0.5) {
                err += 1;
            }
        }
        println!("{thr}\t{tp}\t{fp}\t{err}");
    }
    // the rule-based caller for comparison: PASS records
    if t == "real" {
        let (mut tp, mut fp, mut err) = (0, 0, 0);
        for r in &rows {
            let keep = r.filter == "PASS";
            if keep && r.real {
                tp += 1;
            }
            if keep && !r.real {
                fp += 1;
            }
            if keep != r.real {
                err += 1;
            }
        }
        println!("PASS\t{tp}\t{fp}\t{err}");
    }
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let res = match args.get(1).map(String::as_str) {
        Some("count") => count(&args),
        Some("sv-count") => sv_count(&args),
        Some("sv-open") => sv_open(&args),
        Some("cnv-count") => cnv_count(&args),
        Some("label") => label(&args),
        Some("train") => train(&args),
        Some("merge") => merge(&args),
        Some("score") => score(&args),
        _ => {
            eprintln!("call-wgs-validate count|sv-count|sv-open|cnv-count|label|train|merge|score (docs/manual/validate.md)");
            std::process::exit(2);
        }
    };
    if let Err(e) = res {
        eprintln!("call-wgs-validate: {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// two alleles that differ in one base are one homozygous insertion; a shorter one is another event
    #[test]
    fn insertions_with_open_middle() {
        let t: Vec<Inserted> = [("c", 1000, 6000, "0|1"), ("c", 1003, 6001, "1|0"), ("c", 5000, 300, "0|1")].map(|x| (x.0.to_string(), x.1, x.2, x.3.to_string())).into();
        let m = |pos, known, gt| open_match(&t, "c", pos, known, gt);
        assert_eq!((m(1010, 400, "1/1"), m(1010, 400, "0/1"), m(5000, 200, "0/1"), m(5000, 500, "0/1"), m(3000, 200, "0/1")), (Some(true), Some(false), Some(true), None, None));
    }

    #[test]
    fn counts_by_type_and_side() {
        let r = |rf: &str, alt: &str, t: &str, q: &str| format!("chr1\t1\t.\t{rf}\t{alt}\t.\t.\t.\tGT:BD\t{t}\t{q}").split('\t').map(str::to_string).collect::<Vec<_>>();
        let recs = [r("A", "G", "0/1:TP", "0/1:TP"), r("A", "C", ".:.", "0/1:FP"), r("AT", "A", "1/1:FN", ".:."), r("A", "C,AT", ".:.", "1/2:FP")];
        let bed = |a, b| Regions::from([("chr1".to_string(), vec![(a, b)])]);
        let c = count_ga4gh(&recs, &bed(0, 9));
        assert_eq!((c[0].tp, c[0].fn_, c[0].qtp, c[0].fp), (1, 0, 1, 1));
        assert_eq!((c[1].tp, c[1].fn_, c[1].qtp, c[1].fp), (0, 1, 0, 1));
        // the region starts one base behind POS: only the deletion with two bases of REF touches it
        let c = count_ga4gh(&recs, &bed(1, 9));
        assert_eq!((c[0].tp, c[0].qtp, c[0].fp, c[1].fn_, c[1].fp), (0, 0, 0, 1, 0));
    }
}
