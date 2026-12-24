//! Whole runs on simulated reads with known variants: the files of a run, the same variants from
//! every number of threads, the error codes, the MCP server and the manual.
use serde_json::{Value, json};
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

const EXE: &str = env!("CARGO_BIN_EXE_call-wgs");
const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const LEN: usize = 40_000;
/// 0-based places of a heterozygous SNV, a homozygous deletion of 3 bases, a heterozygous insertion of 4
const SNV: usize = 10_000;
const DEL: usize = 20_000;
const INS: usize = 30_000;
/// a deletion of 2 bases that only the forward reads show
const ONE: usize = 35_000;
/// more heterozygous SNVs in one cluster than it takes as candidates (CALLWGS_CL_REST)
const DENSE: [usize; 8] = [15_000, 15_007, 15_015, 15_021, 15_030, 15_038, 15_044, 15_053];

struct Rng(u64);
impl Rng {
    fn next(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 33) % n as u64) as usize
    }
}

/// reference, BAM (30x, pairs of 100 bases) and both indexes in a new folder
fn data(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("callwgs_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut r = Rng(7);
    let mut seq: Vec<u8> = (0..LEN).map(|_| b"ACGT"[r.next(4)]).collect();
    // unambiguous places for the variants
    seq[SNV] = b'A';
    DENSE.iter().for_each(|&p| seq[p] = b'A');
    seq[DEL..DEL + 5].copy_from_slice(b"GACTG");
    seq[ONE..ONE + 4].copy_from_slice(b"GACT");
    seq[INS..INS + 2].copy_from_slice(b"GC");
    let mut fa = String::from(">chr1\n");
    for l in seq.chunks(60) {
        fa += std::str::from_utf8(l).unwrap();
        fa.push('\n');
    }
    std::fs::write(dir.join("r.fa"), fa).unwrap();
    let mut recs: Vec<(usize, String)> = vec![];
    for i in 0..6000 {
        let hap = r.next(2);
        let start = r.next(LEN - 420);
        for (k, s) in [start, start + 300].into_iter().enumerate() {
            let (mut b, mut cig, mut p) = (vec![], vec![], s);
            let mut run = 0;
            while b.len() < 100 {
                b.push(if (p == SNV || DENSE.contains(&p)) && hap == 0 { b'G' } else { seq[p] });
                run += 1;
                p += 1;
                if p == DEL + 1 && b.len() < 100 {
                    cig.push(format!("{run}M3D"));
                    (run, p) = (0, p + 3);
                } else if p == ONE + 1 && k == 0 && b.len() < 100 {
                    cig.push(format!("{run}M2D"));
                    (run, p) = (0, p + 2);
                } else if p == INS + 1 && hap == 1 && b.len() < 95 {
                    cig.push(format!("{run}M4I"));
                    b.extend_from_slice(b"TTAA");
                    run = 0;
                }
            }
            if run > 0 {
                cig.push(format!("{run}M"));
            }
            let (flag, mate, tlen) = if k == 0 { (99, s + 300, 400) } else { (147, start, -400) };
            recs.push((s, format!("p{i}\t{flag}\tchr1\t{}\t60\t{}\t=\t{}\t{tlen}\t{}\t{}\tRG:Z:a", s + 1, cig.concat(), mate + 1, String::from_utf8(b).unwrap(), "I".repeat(100))));
        }
    }
    recs.sort();
    let sam = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{LEN}\n@RG\tID:a\tSM:SIM\n{}\n", recs.iter().map(|x| x.1.as_str()).collect::<Vec<_>>().join("\n"));
    // SAM to BAM with noodles, index with gc-io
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
    assert!(run(&dir, &["faidx", "r.fa"]).status.success());
    dir
}

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(EXE).current_dir(dir).args(args).output().unwrap()
}

fn text(p: PathBuf) -> String {
    std::fs::read_to_string(p).unwrap()
}

fn records(vcf: &str) -> Vec<String> {
    vcf.lines().filter(|l| !l.starts_with('#')).map(str::to_string).collect()
}

#[test]
fn finds_the_variants_and_writes_all_files() {
    let d = data("run");
    let o = run(&d, &["call", "--bam", "s.bam", "--ref", "r.fa", "--out", "a.vcf.gz", "--threads", "2", "--chunk", "7000"]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    for e in ["vcf.gz", "vcf.gz.tbi", "json", "report.json", "html", "log.jsonl", "log.txt"] {
        assert!(d.join(format!("a.{e}")).is_file(), "a.{e} missing");
    }
    assert!(!d.join("a.vcf.gz.tmp").exists());
    // the same variants as text, with one thread and another chunk size
    assert!(run(&d, &["call", "--bam", "s.bam", "--ref", "r.fa", "--out", "b.vcf", "--threads", "1", "--chunk", "250000"]).status.success());
    let rec = records(&text(d.join("b.vcf")));
    let short: Vec<String> = rec.iter().map(|l| l.split('\t').collect::<Vec<_>>()).filter(|f| f[6] == "PASS").map(|f| format!("{} {} {} {}", f[1], f[3], f[4], &f[9][..3])).collect();
    let mut want = vec![format!("{} A G 0/1", SNV + 1)];
    want.extend(DENSE.iter().map(|p| format!("{} A G 0/1", p + 1)));
    want.extend([format!("{} GACT G 1/1", DEL + 1), format!("{} G GTTAA 0/1", INS + 1)]);
    assert_eq!(short, want);
    // rejected, but not lost
    let one: Vec<&String> = rec.iter().filter(|l| l.contains("\tStrand\t")).collect();
    assert!(one.len() == 1 && one[0].starts_with(&format!("chr1\t{}\t.\tGAC\tG\t", ONE + 1)), "{one:?}");
    let mut gz = vec![];
    std::io::Read::read_to_end(&mut noodles::bgzf::io::Reader::new(std::fs::File::open(d.join("a.vcf.gz")).unwrap()), &mut gz).unwrap();
    assert_eq!(records(&String::from_utf8(gz).unwrap()), rec);

    // the ends of the contig have few reads; the list does not depend on chunks and threads
    let bed = |n: &str| {
        let mut t = String::new();
        std::io::Read::read_to_string(&mut noodles::bgzf::io::Reader::new(std::fs::File::open(d.join(n)).unwrap()), &mut t).unwrap();
        t
    };
    let low = bed("a.lowdepth.bed.gz");
    assert_eq!(low, bed("b.lowdepth.bed.gz"));
    let rows: Vec<Vec<usize>> = low.lines().map(|l| l.split('\t').skip(1).map(|x| x.parse().unwrap()).collect()).collect();
    assert_eq!((rows[0][0], rows.last().unwrap()[1]), (0, LEN));
    assert!(rows.iter().all(|r| r[0] < r[1] && r[2] < 10) && d.join("a.lowdepth.bed.gz.tbi").is_file());

    let j: Value = serde_json::from_str(&text(d.join("a.json"))).unwrap();
    assert_eq!(j["low_depth"]["bases"], json!(rows.iter().map(|r| r[1] - r[0]).sum::<usize>()));
    assert_eq!((&j["schema"], &j["sample"]), (&json!("genome.call.v1"), &json!("SIM")));
    assert_eq!((&j["snv"]["n"], &j["indel"]["n"], &j["deletion"]["hom"]), (&json!(1 + DENSE.len()), &json!(2), &json!(1)));
    let depth = j["depth"].as_f64().unwrap();
    assert!((25.0..35.0).contains(&depth), "{depth}");
    let rep: Value = serde_json::from_str(&text(d.join("a.report.json"))).unwrap();
    assert_eq!(rep["schema"], "genome.report.v1");
    let log: Vec<Value> = text(d.join("a.log.jsonl")).lines().map(|l| serde_json::from_str(l).unwrap()).collect();
    assert_eq!((&log[0]["kind"], &log[0]["seq"]), (&json!("header"), &json!(1)));
    let last = log.last().unwrap();
    assert_eq!((&last["kind"], &last["ok"]), (&json!("end_run"), &json!(true)));
    let call = log.iter().find(|e| e["kind"] == "end" && e["step"] == "call").unwrap();
    assert_eq!(call["counts"]["records"].as_u64().unwrap(), call["counts"]["pass"].as_u64().unwrap() + call["counts"]["filtered"].as_u64().unwrap());

    // overlapping regions in any order: every variant once, in order
    assert!(run(&d, &["call", "--bam", "s.bam", "--ref", "r.fa", "--out", "c.vcf", "--region", "chr1:15000-40000", "--region", "chr1:1-25000"]).status.success());
    assert_eq!(records(&text(d.join("c.vcf"))), rec);
    // page and report again, diagnostic package
    std::fs::remove_file(d.join("a.html")).unwrap();
    assert!(run(&d, &["html", "a.json"]).status.success() && d.join("a.html").is_file());
    let t = run(&d, &["report", "a.json", "--text", "de"]);
    assert!(String::from_utf8_lossy(&t.stdout).contains("Kernaussagen"));
    assert!(run(&d, &["diag", "a"]).status.success() && d.join("a.diag.tar").is_file());
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn errors_have_codes() {
    let d = data("err");
    let fails = |args: &[&str], code: &str, rc: i32| {
        let o = run(&d, args);
        let e = String::from_utf8_lossy(&o.stderr).into_owned();
        assert!(e.contains(code) && o.status.code() == Some(rc), "{args:?}: expected {code}, got {e}");
    };
    let call = |bam: &'static str, rf: &'static str| vec!["call", "--bam", bam, "--ref", rf, "--out", "x.vcf.gz"];
    fails(&["call", "--bam", "s.bam"], "CW-E001", 2);
    fails(&["nothing"], "CW-E001", 2);
    fails(&call("no.bam", "r.fa"), "CW-E010", 1);
    assert!(text(d.join("x.log.jsonl")).lines().last().unwrap().contains("\"code\":\"CW-E010\""));
    std::fs::write(d.join("empty.bam"), b"").unwrap();
    fails(&call("empty.bam", "r.fa"), "CW-E011", 1);
    fails(&call(".", "r.fa"), "CW-E012", 1);
    std::fs::copy(d.join("s.bam"), d.join("noindex.bam")).unwrap();
    fails(&call("noindex.bam", "r.fa"), "CW-E013", 1);
    std::fs::write(d.join("bad.bam"), b"not a bam").unwrap();
    std::fs::copy(d.join("s.bam.bai"), d.join("bad.bam.bai")).unwrap();
    fails(&call("bad.bam", "r.fa"), "CW-E014", 1);
    // cut in the middle: an error, never a short VCF under the final name
    let b = std::fs::read(d.join("s.bam")).unwrap();
    std::fs::write(d.join("cut.bam"), &b[..b.len() / 2]).unwrap();
    std::fs::copy(d.join("s.bam.bai"), d.join("cut.bam.bai")).unwrap();
    fails(&call("cut.bam", "r.fa"), "CW-E014", 1);
    assert!(!d.join("x.vcf.gz").exists() && !d.join("x.vcf.gz.tmp").exists());
    std::fs::copy(d.join("r.fa"), d.join("nofai.fa")).unwrap();
    fails(&call("s.bam", "nofai.fa"), "CW-E015", 1);
    std::fs::write(d.join("other.fa"), ">chr1\nACGTACGT\n").unwrap();
    assert!(run(&d, &["faidx", "other.fa"]).status.success());
    fails(&call("s.bam", "other.fa"), "CW-E016", 1);
    let mut a = call("s.bam", "r.fa");
    a.extend(["--region", "chr9"]);
    fails(&a, "CW-E017", 1);
    fails(&["html", "x.json"], "CW-E021", 1);
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn every_mcp_tool_answers() {
    let d = data("mcp");
    let prefix = d.join("m").to_string_lossy().into_owned();
    let path = |n: &str| d.join(n).to_string_lossy().into_owned();
    let mut child = Command::new(EXE).arg("mcp").stdin(Stdio::piped()).stdout(Stdio::piped()).spawn().unwrap();
    let mut inp = child.stdin.take().unwrap();
    let mut out = BufReader::new(child.stdout.take().unwrap());
    let mut id = 0;
    let mut call = |method: &str, params: Value| -> Value {
        id += 1;
        writeln!(inp, "{}", json!({"jsonrpc": "2.0", "id": id, "method": method, "params": params})).unwrap();
        let mut l = String::new();
        out.read_line(&mut l).unwrap();
        serde_json::from_str::<Value>(&l).unwrap()["result"].clone()
    };
    assert_eq!(call("initialize", json!({}))["serverInfo"]["name"], "call-wgs");
    let names: Vec<String> = call("tools/list", json!({}))["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap().to_string()).collect();
    assert_eq!(names, ["run_start", "run_status", "run_cancel", "result_read", "variants_read", "log_read", "explain", "version"]);
    let mut tool = |name: &str, args: Value| -> Value {
        let r = call("tools/call", json!({"name": name, "arguments": args}));
        assert_eq!(r["isError"], false, "{name}: {r}");
        r["structuredContent"].clone()
    };
    let id = tool("run_start", json!({"input": path("s.bam"), "reference": path("r.fa"), "prefix": prefix, "threads": 2}))["run_id"].clone();
    let mut state = Value::Null;
    for _ in 0..600 {
        state = tool("run_status", json!({"run_id": id}))["state"].clone();
        if state != "running" {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    assert_eq!(state, "finished");
    assert_eq!(tool("result_read", json!({"prefix": prefix}))["snv"]["n"], json!(1 + DENSE.len()));
    assert_eq!(tool("result_read", json!({"prefix": prefix, "contig": "chr1"}))["indel"], 2);
    let v = tool("variants_read", json!({"prefix": prefix, "region": format!("chr1:{}-{}", SNV - 50, SNV + 50)}));
    assert!(v["records"][0].as_str().unwrap().contains("\tA\tG\t"), "{v}");
    assert!(tool("log_read", json!({"prefix": prefix, "kind": "decision"}))["matched"].as_u64().unwrap() >= 3);
    assert_eq!(tool("explain", json!({"prefix": prefix, "subject": "sex"}))["decisions"][0]["decision"], "not_determined");
    assert_eq!(tool("run_cancel", json!({"run_id": id}))["stopped"], false);
    assert_eq!(tool("version", json!({}))["result_schema"], "genome.call.v1");
    let res = call("resources/list", json!({}));
    assert!(res["resources"].as_array().unwrap().iter().any(|r| r["uri"] == "call-wgs://manual/log"));
    drop(inp);
    child.wait().unwrap();
    std::fs::remove_dir_all(&d).ok();
}

fn manual() -> Vec<PathBuf> {
    std::fs::read_dir(format!("{ROOT}/docs/manual")).unwrap().map(|e| e.unwrap().path()).collect()
}

#[test]
fn manual_links_commands_and_switches() {
    let mut files = manual();
    files.extend(["README.md", "validation/README.md"].map(|f| Path::new(ROOT).join(f)));
    for f in &files {
        for l in text(f.clone()).split("](").skip(1).map(|r| r.split(')').next().unwrap().to_string()) {
            if !l.starts_with("http") && !l.starts_with('#') {
                assert!(f.parent().unwrap().join(&l).exists(), "{}: link {l} does not resolve", f.display());
            }
        }
    }
    let all: String = manual().into_iter().map(text).collect();
    let usage = String::from_utf8_lossy(&run(Path::new(ROOT), &[]).stderr).into_owned();
    for c in ["call", "sv", "cnv", "html", "report", "diag", "mcp", "faidx", "--version"] {
        assert!(usage.contains(&format!("call-wgs {c}")) && all.contains(&format!("call-wgs {c}")), "{c}");
    }
    // the table of switches holds every default of src/cfg.rs
    let sw = text(Path::new(ROOT).join("docs/manual/switches.md"));
    for l in text(Path::new(ROOT).join("src/cfg.rs")).lines().filter_map(|l| l.trim().strip_prefix("(\"CALLWGS_")) {
        let v: Vec<&str> = l.split('"').collect();
        assert!(sw.contains(&format!("| `CALLWGS_{}` | {} |", v[0], v[2])), "{}", v[0]);
    }
}
