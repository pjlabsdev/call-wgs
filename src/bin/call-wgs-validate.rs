//! call-wgs-validate: measurement and model training for call-wgs.
//!
//!   call-wgs-validate count --ga4gh output.vcf.gz --tool NAME --sample NAME
//!       true positives, false negatives and false positives by type from the ga4gh output of rtg
//!       vcfeval, as TSV lines: tool, sample, type, TP, FN, FP, recall, precision, F1
//!   call-wgs-validate label --calls FEAT.vcf --tp-squash TP.vcf.gz --fp-squash FP.vcf.gz --tp-gt TP.vcf.gz --out TABLE.tsv
//!       one row per written record of a CALLWGS_FEATURES=1 run: position, alleles, called GT,
//!       label "allele real" (in the vcfeval --squash-ploidy true positives), label "GT right"
//!       (in the plain vcfeval true positives), then the features
//!   call-wgs-validate train --table A.tsv[,B.tsv] --target real|gt --out MODEL.txt
//!   call-wgs-validate score --table A.tsv --model MODEL.txt --target real|gt

#[path = "../gbdt.rs"]
#[allow(dead_code)]
mod gbdt;

use std::collections::HashSet;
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

#[derive(Default, Clone, Copy)]
struct Count {
    tp: u64,
    fn_: u64,
    qtp: u64,
    fp: u64,
}

/// [SNV, INDEL] of a ga4gh VCF: column 10 is the truth, 11 the calls; recall counts truth records,
/// precision call records. A record is an SNV when every allele of its genotype has one base.
fn count_ga4gh(recs: &[Vec<String>]) -> [Count; 2] {
    let mut c = [Count::default(); 2];
    for f in recs {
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
    for (t, k) in ["SNV", "INDEL"].iter().zip(count_ga4gh(&records(&need(args, "--ga4gh")?)?)) {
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

struct Row {
    filter: String,
    real: bool,
    gt_ok: bool,
    x: Vec<f32>,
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
        Some("label") => label(&args),
        Some("train") => train(&args),
        Some("score") => score(&args),
        _ => {
            eprintln!("call-wgs-validate count|label|train|score (docs/manual/validate.md)");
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

    #[test]
    fn counts_by_type_and_side() {
        let r = |rf: &str, alt: &str, t: &str, q: &str| format!("chr1\t1\t.\t{rf}\t{alt}\t.\t.\t.\tGT:BD\t{t}\t{q}").split('\t').map(str::to_string).collect::<Vec<_>>();
        let c = count_ga4gh(&[r("A", "G", "0/1:TP", "0/1:TP"), r("A", "C", ".:.", "0/1:FP"), r("AT", "A", "1/1:FN", ".:."), r("A", "C,AT", ".:.", "1/2:FP")]);
        assert_eq!((c[0].tp, c[0].fn_, c[0].qtp, c[0].fp), (1, 0, 1, 1));
        assert_eq!((c[1].tp, c[1].fn_, c[1].qtp, c[1].fp), (0, 1, 0, 1));
    }
}
