//! `call-wgs sv` on simulated reads: a heterozygous deletion, a homozygous insertion and a
//! heterozygous inversion are found at their place, with sequence and genotype.
use serde_json::{Value, json};
use std::process::Command;

const LEN: usize = 80_000;
const DEL: (usize, usize) = (20_000, 20_400);
const INS: usize = 40_000;
const INV: (usize, usize) = (60_000, 62_000);

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect()
}

/// a base of a haplotype: letter, place in the reference, strand
type Base = (u8, Option<(usize, bool)>);

/// the longest stretch that lies in one piece on the reference: start and end in the read
fn stretch(r: &[Base]) -> (usize, usize) {
    let mut best = (0, 0);
    let mut a = 0;
    for i in 1..=r.len() {
        let on = i < r.len() && match (r[i - 1].1, r[i].1) { (Some(x), Some(y)) => x.1 == y.1 && if x.1 { y.0 == x.0 + 1 } else { x.0 == y.0 + 1 }, _ => false };
        if !on {
            if r[a].1.is_some() && i - a > best.1 - best.0 {
                best = (a, i);
            }
            a = i;
        }
    }
    best
}

#[test]
fn finds_structural_variants() {
    let dir = std::env::temp_dir().join(format!("callwgs_sv_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut x = 11u64;
    let mut rnd = |n: usize| {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((x >> 33) % n as u64) as usize
    };
    let mut seq: Vec<u8> = (0..LEN).map(|_| b"ACGT"[rnd(4)]).collect();
    let mut ins: Vec<u8> = (0..250).map(|_| b"ACGT"[rnd(4)]).collect();
    // no base in common at the ends, so that every place is unambiguous
    (seq[DEL.0 - 1], seq[DEL.0], seq[DEL.1 - 1], seq[DEL.1]) = (b'A', b'C', b'G', b'T');
    (seq[INS - 1], seq[INS], ins[0], ins[249]) = (b'A', b'C', b'G', b'T');
    let base = |i: usize| (seq[i], Some((i, true)));
    let haps: Vec<Vec<Base>> = (0..2)
        .map(|h| {
            let mut v: Vec<Base> = vec![];
            for i in 0..LEN {
                if i == INS {
                    v.extend(ins.iter().map(|b| (*b, None)));
                }
                if h == 0 && (DEL.0..DEL.1).contains(&i) {
                    continue;
                }
                if h == 1 && (INV.0..INV.1).contains(&i) {
                    let j = INV.0 + INV.1 - 1 - i;
                    v.push((rc(&[seq[j]])[0], Some((j, false))));
                } else {
                    v.push(base(i));
                }
            }
            v
        })
        .collect();
    let mut fa = String::from(">chr1\n");
    for l in seq.chunks(60) {
        fa += std::str::from_utf8(l).unwrap();
        fa.push('\n');
    }
    std::fs::write(dir.join("r.fa"), fa).unwrap();
    let mut recs: Vec<(usize, String)> = vec![];
    for i in 0..LEN * 36 / 300 {
        let h = &haps[rnd(2)];
        let len = 380 + rnd(60);
        let s = rnd(h.len() - len);
        let parts = [&h[s..s + 150], &h[s + len - 150..s + len]].map(|r| {
            let (a, b) = stretch(r);
            let fw = b - a < 30 || r[a].1.unwrap().1;
            let bases: Vec<u8> = r.iter().map(|x| x.0).collect();
            // place, forward on the reference, CIGAR, bases as in the BAM
            let at = (b - a >= 30).then(|| if fw { r[a].1.unwrap().0 } else { r[b - 1].1.unwrap().0 });
            let (l, t) = if fw { (a, 150 - b) } else { (150 - b, a) };
            let cig = [(l, 'S'), (b - a, 'M'), (t, 'S')].iter().filter(|c| c.0 > 0).map(|c| format!("{}{}", c.0, c.1)).collect::<String>();
            (at, fw, cig, if fw { bases } else { rc(&bases) })
        });
        for k in 0..2 {
            let (me, mate) = (&parts[k], &parts[1 - k]);
            // the second read of a pair is sequenced from the other strand
            let rev = |k: usize, p: &(Option<usize>, bool, String, Vec<u8>)| p.0.is_some() && p.1 == (k == 1);
            let Some(pos) = me.0.or(mate.0) else { continue };
            let mpos = mate.0.unwrap_or(pos);
            let flag = 1 + if k == 0 { 0x40 } else { 0x80 } + if me.0.is_none() { 4 } else { 0 } + if mate.0.is_none() { 8 } else { 0 } + if rev(k, me) { 0x10 } else { 0 } + if rev(1 - k, mate) { 0x20 } else { 0 };
            let proper = me.0.is_some() && mate.0.is_some() && rev(k, me) != rev(1 - k, mate) && pos.abs_diff(mpos) < 1000;
            let tlen = if proper { if pos <= mpos { len as i64 } else { -(len as i64) } } else { 0 };
            // an unmapped read is stored as sequenced
            let b = if me.0.is_none() && k == 1 { rc(&me.3) } else { me.3.clone() };
            let (mq, cig) = if me.0.is_some() { (60, me.2.as_str()) } else { (0, "*") };
            recs.push((pos, format!("p{i}\t{}\tchr1\t{}\t{mq}\t{cig}\t=\t{}\t{tlen}\t{}\t{}\tRG:Z:a", flag + if proper { 2 } else { 0 }, pos + 1, mpos + 1, String::from_utf8(b).unwrap(), "I".repeat(150))));
        }
    }
    recs.sort();
    let sam = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{LEN}\n@RG\tID:a\tSM:SIM\n{}\n", recs.iter().map(|x| x.1.as_str()).collect::<Vec<_>>().join("\n"));
    let mut rd = noodles::sam::io::Reader::new(sam.as_bytes());
    let h = rd.read_header().unwrap();
    let mut w = noodles::bam::io::Writer::new(std::fs::File::create(dir.join("s.bam")).unwrap());
    w.write_header(&h).unwrap();
    for x in rd.records() {
        use noodles::sam::alignment::io::Write;
        w.write_alignment_record(&h, &x.unwrap()).unwrap();
    }
    w.try_finish().unwrap();
    drop(w);
    gc_io::bam::build_index(dir.join("s.bam"), 0, 1).unwrap().write(std::fs::File::create(dir.join("s.bam.bai")).unwrap()).unwrap();
    let run = |a: &[&str]| Command::new(env!("CARGO_BIN_EXE_call-wgs")).current_dir(&dir).args(a).output().unwrap();
    assert!(run(&["faidx", "r.fa"]).status.success());
    for (out, t) in [("a.sv.vcf.gz", "2"), ("b.sv.vcf", "1")] {
        let o = run(&["sv", "--bam", "s.bam", "--ref", "r.fa", "--out", out, "--threads", t]);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    }
    for e in ["vcf.gz", "vcf.gz.tbi", "json", "report.json", "html", "log.jsonl", "log.txt"] {
        assert!(dir.join(format!("a.sv.{e}")).is_file(), "a.sv.{e} missing");
    }
    let mut gz = String::new();
    std::io::Read::read_to_string(&mut noodles::bgzf::io::Reader::new(std::fs::File::open(dir.join("a.sv.vcf.gz")).unwrap()), &mut gz).unwrap();
    let vcf = std::fs::read_to_string(dir.join("b.sv.vcf")).unwrap();
    assert_eq!(gz, vcf);
    let rec: Vec<Vec<&str>> = vcf.lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').collect()).collect();
    let got: Vec<String> = rec.iter().map(|f| format!("{} {} {} {}", f[1], f[7].split(';').next().unwrap(), f[7].split("SVLEN=").nth(1).unwrap().split(';').next().unwrap(), &f[9][..3])).collect();
    assert_eq!(got, [format!("{} SVTYPE=DEL -400 0/1", DEL.0), format!("{INS} SVTYPE=INS 250 1/1"), format!("{} SVTYPE=INV 0 0/1", INV.0)]);
    assert_eq!(rec[1][4], format!("A{}", String::from_utf8(ins).unwrap()));
    let j: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("a.sv.json")).unwrap()).unwrap();
    assert_eq!((&j["schema"], &j["sample"], &j["deletion"]["het"], &j["insertion"]["hom"]), (&json!("genome.sv.v1"), &json!("SIM"), &json!(1), &json!(1)));
    std::fs::remove_dir_all(&dir).ok();
}
