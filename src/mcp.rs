//! `call-wgs mcp`: Model Context Protocol server over stdio (JSON-RPC 2.0, one message per line), so
//! that Claude and other agents can run call-wgs and read what it did. It shows the same data as the
//! result files and the run log, never other data, and works only on this computer: it starts the
//! program itself as a child process and reads files, nothing goes over the network.
//! Tools: run_start, run_status, run_cancel (stops a run: the only changing action), result_read,
//! variants_read, log_read, explain, version. Resources: the manual pages and the files of the runs it started.

use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::io::{BufRead, Write};
use std::process::{Child, Command, Stdio};

const PROTOCOL: &str = "2025-06-18";

/// manual pages, compiled in
pub const PAGES: &[(&str, &str)] = &[
    ("index", include_str!("../docs/manual/README.md")),
    ("call", include_str!("../docs/manual/call.md")),
    ("sv", include_str!("../docs/manual/sv.md")),
    ("cnv", include_str!("../docs/manual/cnv.md")),
    ("method", include_str!("../docs/manual/method.md")),
    ("output", include_str!("../docs/manual/output.md")),
    ("report", include_str!("../docs/manual/report.md")),
    ("log", include_str!("../docs/manual/log.md")),
    ("mcp", include_str!("../docs/manual/mcp.md")),
    ("diag", include_str!("../docs/manual/diag.md")),
    ("switches", include_str!("../docs/manual/switches.md")),
    ("errors", include_str!("../docs/manual/errors.md")),
    ("validate", include_str!("../docs/manual/validate.md")),
];

struct Run {
    prefix: String,
    child: Child,
    cancelled: bool,
}

struct Server {
    runs: BTreeMap<String, Run>,
    next: u64,
}

fn tools() -> Value {
    let s = |props: Value, req: &[&str]| json!({"type": "object", "properties": props, "required": req});
    json!([
        {"name": "run_start", "title": "Start a calling run",
         "description": "Start call-wgs on this computer: SNVs and small indels (command call, the default), structural variants of 50 bases or more (sv) or copy numbers from the read depth (cnv) from one BAM or CRAM (with index) against its reference FASTA (with .fai). Results and the run log are written to PREFIX.*; give each command its own prefix. A 30x genome takes about 20 minutes on 10 cores with call. Returns a run_id.",
         "inputSchema": s(json!({"command": {"type": "string", "enum": ["call", "sv", "cnv"]}, "input": {"type": "string", "description": "file.bam or file.cram"}, "reference": {"type": "string", "description": "FASTA the reads were aligned to"}, "prefix": {"type": "string", "description": "output prefix, e.g. /data/out/SAMPLE"}, "threads": {"type": "integer"}, "regions": {"type": "array", "items": {"type": "string"}, "description": "e.g. chr20 or chr20:1000000-2000000; default all chromosomes"}, "sample": {"type": "string"}}), &["input", "reference", "prefix"]),
         "annotations": {"readOnlyHint": false, "destructiveHint": false, "openWorldHint": false}},
        {"name": "run_status", "title": "Status and progress of a run",
         "description": "State (running, finished, failed, interrupted, cancelled), last step, progress with estimated time left, and the error with its code if the run failed. Give run_id, or prefix for any run with a log.",
         "inputSchema": s(json!({"run_id": {"type": "string"}, "prefix": {"type": "string"}}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "run_cancel", "title": "Stop a run",
         "description": "Stops a run that this server started. Its partial files stay; the log ends without end_run.",
         "inputSchema": s(json!({"run_id": {"type": "string"}}), &["run_id"]),
         "annotations": {"readOnlyHint": false, "destructiveHint": true, "openWorldHint": false}},
        {"name": "result_read", "title": "Read the result",
         "description": "Key numbers of a finished run: PREFIX.json (schema genome.call.v1, genome.sv.v1 or genome.cnv.v1): numbers by kind, depth, counts per chromosome, for sv and cnv also the longest ones. With contig only the counts of that chromosome. The variants themselves are in PREFIX.vcf.gz; use variants_read for a region.",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "contig": {"type": "string"}}), &["prefix"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "variants_read", "title": "Read the variants of a region",
         "description": "VCF records of PREFIX.vcf.gz in a region through its index, at most limit (default 100).",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "region": {"type": "string", "description": "chr20:1000000-1010000"}, "limit": {"type": "integer"}}), &["prefix", "region"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "log_read", "title": "Read and filter the run log",
         "description": "Events of PREFIX.log.jsonl (schema genome.log.v1), filtered by kind (header, begin, end, progress, decision, note, warn, error, end_run), step, text contained, and events after a sequence number. At most limit events (default 200), the last ones when more match.",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "kind": {"type": "string"}, "step": {"type": "string"}, "contains": {"type": "string"}, "after_seq": {"type": "integer"}, "limit": {"type": "integer"}}), &["prefix"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "explain", "title": "Explain a decision",
         "description": "What the run decided on its own about one subject, with reason and values: reference (genome build), sample, sex, or filter NAME (ML, QD, FS, LowQual, ...).",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "subject": {"type": "string"}}), &["prefix", "subject"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "version", "title": "Program version",
         "description": "Version and commit of call-wgs, the schemas it writes and its default settings.",
         "inputSchema": s(json!({}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}}
    ])
}

/// records of a region of a VCF.gz: all matches counted, the first `limit` returned
fn variants(path: &str, region: &str, limit: usize) -> Result<(usize, Vec<String>), String> {
    let (chrom, range) = region.rsplit_once(':').ok_or("region: chr:start-end expected")?;
    let (a, b) = range.split_once('-').ok_or("region: chr:start-end expected")?;
    let pos = |s: &str| s.replace(',', "").parse::<u64>().map_err(|_| format!("region: bad number {s}"));
    let (a, b) = (pos(a)?, pos(b)?);
    let e = |e: std::io::Error| format!("{path}: {e}");
    let mut rd = noodles::tabix::io::indexed_reader::Builder::default().build_from_path(path).map_err(e)?;
    let region: noodles::core::Region = format!("{chrom}:{a}-{b}").parse().map_err(|x| format!("region: {x}"))?;
    let (mut n, mut out) = (0, vec![]);
    for r in rd.query(&region).map_err(e)? {
        n += 1;
        if out.len() < limit {
            out.push(r.map_err(e)?.as_ref().to_string());
        }
    }
    Ok((n, out))
}

fn read_log(prefix: &str) -> Result<Vec<Value>, String> {
    let p = format!("{prefix}.log.jsonl");
    let s = std::fs::read_to_string(&p).map_err(|e| format!("{p}: {e}"))?;
    Ok(s.lines().filter_map(|l| serde_json::from_str(l).ok()).collect())
}

fn str_arg<'a>(a: &'a Value, k: &str) -> Option<&'a str> {
    a.get(k).and_then(|v| v.as_str()).filter(|s| !s.is_empty())
}

impl Server {
    fn status_of(&mut self, run_id: Option<&str>, prefix: Option<&str>) -> Result<Value, String> {
        let (prefix, mut state) = match run_id {
            Some(id) => {
                let r = self.runs.get_mut(id).ok_or(format!("unknown run_id {id}"))?;
                let st = match r.child.try_wait() {
                    Ok(None) => "running",
                    Ok(Some(_)) if r.cancelled => "cancelled",
                    Ok(Some(e)) if e.success() => "finished",
                    Ok(Some(_)) => "failed",
                    Err(_) => "unknown",
                };
                (r.prefix.clone(), Some(st))
            }
            None => (prefix.ok_or("give run_id or prefix")?.to_string(), None),
        };
        let ev = read_log(&prefix).unwrap_or_default();
        let last = |k: &str| ev.iter().rev().find(|e| e["kind"] == k).cloned();
        let err = last("error");
        let end = last("end_run");
        if state.is_none() {
            state = Some(if err.is_some() { "failed" } else if end.is_some() { "finished" } else if ev.is_empty() { "no log" } else { "running or interrupted" });
        }
        let step = ev.iter().rev().find(|e| e["kind"] == "begin" || e["kind"] == "end").map(|e| json!({"step": e["step"], "kind": e["kind"], "t": e["t"]}));
        Ok(json!({"prefix": prefix, "state": state, "progress": last("progress"), "last_step": step, "error": err, "end": end, "events": ev.len()}))
    }

    fn call(&mut self, name: &str, a: &Value) -> Result<Value, String> {
        match name {
            "run_start" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let (input, reference) = (str_arg(a, "input").ok_or("input missing")?, str_arg(a, "reference").ok_or("reference missing")?);
                let command = str_arg(a, "command").unwrap_or("call");
                if !["call", "sv", "cnv"].contains(&command) {
                    return Err(format!("command {command}: call, sv or cnv expected"));
                }
                let mut args: Vec<String> = [command, "--bam", input, "--ref", reference, "--out"].map(String::from).to_vec();
                args.push(format!("{prefix}.vcf.gz"));
                if let Some(t) = a.get("threads").and_then(|v| v.as_u64()) {
                    args.extend(["--threads".into(), t.to_string()]);
                }
                if let Some(s) = str_arg(a, "sample") {
                    args.extend(["--sample".into(), s.into()]);
                }
                for r in a.get("regions").and_then(|v| v.as_array()).into_iter().flatten().filter_map(|r| r.as_str()) {
                    args.extend(["--region".into(), r.into()]);
                }
                let exe = std::env::current_exe().map_err(|e| e.to_string())?;
                let child = Command::new(exe).args(&args).stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::null()).spawn().map_err(|e| e.to_string())?;
                self.next += 1;
                let id = format!("run{}", self.next);
                self.runs.insert(id.clone(), Run { prefix: prefix.into(), child, cancelled: false });
                Ok(json!({"run_id": id, "prefix": prefix, "log": format!("{prefix}.log.jsonl")}))
            }
            "run_status" => self.status_of(str_arg(a, "run_id"), str_arg(a, "prefix")),
            "run_cancel" => {
                let id = str_arg(a, "run_id").ok_or("run_id missing")?;
                let r = self.runs.get_mut(id).ok_or(format!("unknown run_id {id}"))?;
                let was = matches!(r.child.try_wait(), Ok(None));
                if was {
                    r.cancelled = true;
                    let _ = r.child.kill();
                    let _ = r.child.wait();
                }
                Ok(json!({"run_id": id, "stopped": was, "note": if was { "run stopped; partial files stay" } else { "the run had already ended" }}))
            }
            "result_read" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let t = std::fs::read_to_string(format!("{prefix}.json")).map_err(|e| format!("no result for {prefix}: {e}"))?;
                let mut j: Value = serde_json::from_str(&t).map_err(|e| format!("{prefix}.json: {e}"))?;
                if let Some(v) = str_arg(a, "contig") {
                    let one = j["contigs"].as_array().and_then(|x| x.iter().find(|c| c["contig"] == v).cloned());
                    j = one.ok_or(format!("no contig {v} in this result"))?;
                }
                Ok(j)
            }
            "variants_read" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let region = str_arg(a, "region").ok_or("region missing")?;
                let limit = a.get("limit").and_then(|v| v.as_u64()).unwrap_or(100) as usize;
                let (n, lines) = variants(&format!("{prefix}.vcf.gz"), region, limit)?;
                Ok(json!({"region": region, "matched": n, "returned": lines.len(), "records": lines}))
            }
            "log_read" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let ev = read_log(prefix)?;
                let limit = a.get("limit").and_then(|v| v.as_u64()).unwrap_or(200) as usize;
                let after = a.get("after_seq").and_then(|v| v.as_u64()).unwrap_or(0);
                let (kind, step, contains) = (str_arg(a, "kind"), str_arg(a, "step"), str_arg(a, "contains"));
                let m: Vec<&Value> = ev
                    .iter()
                    .filter(|e| e["seq"].as_u64().unwrap_or(0) > after)
                    .filter(|e| kind.is_none_or(|k| e["kind"] == k))
                    .filter(|e| step.is_none_or(|s| e["step"].as_str().is_some_and(|x| x == s || x.starts_with(&format!("{s} ")))))
                    .filter(|e| contains.is_none_or(|c| e.to_string().contains(c)))
                    .collect();
                let n = m.len();
                Ok(json!({"matched": n, "returned": n.min(limit), "events": m[n.saturating_sub(limit)..]}))
            }
            "explain" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let g = str_arg(a, "subject").ok_or("subject missing")?;
                let ev = read_log(prefix)?;
                let all: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "decision").collect();
                let hit: Vec<&&Value> = all.iter().filter(|e| e["subject"].as_str().is_some_and(|s| s.eq_ignore_ascii_case(g))).collect();
                if hit.is_empty() {
                    return Err(format!("nothing recorded about {g}; subjects of this run are {}", all.iter().filter_map(|e| e["subject"].as_str()).collect::<Vec<_>>().join(", ")));
                }
                let summary: Vec<String> = hit.iter().map(|d| format!("{}: {} ({})", d["subject"].as_str().unwrap_or(""), d["decision"].as_str().unwrap_or(""), d["reason"].as_str().unwrap_or(""))).collect();
                Ok(json!({"subject": g, "summary": summary, "decisions": hit, "errors": ev.iter().filter(|e| e["kind"] == "error").collect::<Vec<_>>()}))
            }
            "version" => Ok(json!({
                "tool": "call-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": option_env!("CALL_WGS_COMMIT").unwrap_or("unknown"),
                "log_schema": crate::runlog::SCHEMA, "result_schema": crate::stats::SCHEMA, "sv_schema": crate::sv::SCHEMA, "cnv_schema": crate::cnv::SCHEMA, "report_schema": crate::report::SCHEMA,
                "defaults": crate::cfg::DEFAULTS.iter().map(|(k, v)| (k.to_string(), json!(v))).collect::<serde_json::Map<_, _>>(),
            })),
            _ => Err(format!("unknown tool {name}")),
        }
    }

    fn resources(&self) -> Value {
        let mut v: Vec<Value> = PAGES.iter().map(|(n, _)| json!({"uri": format!("call-wgs://manual/{n}"), "name": format!("manual: {n}"), "mimeType": "text/markdown"})).collect();
        for (id, r) in &self.runs {
            for (ext, mime) in [("json", "application/json"), ("report.json", "application/json"), ("html", "text/html"), ("log.jsonl", "application/jsonl"), ("log.txt", "text/plain")] {
                let p = format!("{}.{ext}", r.prefix);
                if std::path::Path::new(&p).is_file() {
                    v.push(json!({"uri": format!("file://{}", abs(&p)), "name": format!("{id}: {ext}"), "mimeType": mime}));
                }
            }
        }
        json!(v)
    }

    fn read_resource(&self, uri: &str) -> Result<Value, String> {
        if let Some(n) = uri.strip_prefix("call-wgs://manual/") {
            let (_, t) = PAGES.iter().find(|(k, _)| *k == n).ok_or(format!("no manual page {n}"))?;
            return Ok(json!({"contents": [{"uri": uri, "mimeType": "text/markdown", "text": t}]}));
        }
        let p = uri.strip_prefix("file://").ok_or("unknown resource")?;
        // only the result and log files of runs started here
        let ok = self.runs.values().any(|r| {
            let rp = abs(&r.prefix);
            ["json", "report.json", "html", "log.jsonl", "log.txt"].iter().any(|e| p == format!("{rp}.{e}"))
        });
        if !ok {
            return Err("only the result and log files of runs started by this server can be read".into());
        }
        let t = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
        Ok(json!({"contents": [{"uri": uri, "text": t}]}))
    }

    fn handle(&mut self, m: &Value) -> Option<Value> {
        let id = m.get("id").cloned();
        let method = m["method"].as_str().unwrap_or("");
        let p = &m["params"];
        let res: Result<Value, (i64, String)> = match method {
            "initialize" => Ok(json!({
                "protocolVersion": p["protocolVersion"].as_str().unwrap_or(PROTOCOL),
                "capabilities": {"tools": {"listChanged": false}, "resources": {"listChanged": false}},
                "serverInfo": {"name": "call-wgs", "title": "call-wgs variants", "version": env!("CARGO_PKG_VERSION")},
                "instructions": "SNVs and small indels, structural variants and copy numbers from a whole-genome BAM or CRAM on this computer. Start with run_start, follow with run_status, then read result_read (key numbers) and variants_read (records of a region). Research use only."
            })),
            "ping" => Ok(json!({})),
            "tools/list" => Ok(json!({"tools": tools()})),
            "tools/call" => {
                let name = p["name"].as_str().unwrap_or("");
                let args = p.get("arguments").cloned().unwrap_or(json!({}));
                Ok(match self.call(name, &args) {
                    Ok(v) => json!({"content": [{"type": "text", "text": serde_json::to_string_pretty(&v).unwrap_or_default()}], "structuredContent": v, "isError": false}),
                    Err(e) => json!({"content": [{"type": "text", "text": e}], "isError": true}),
                })
            }
            "resources/list" => Ok(json!({"resources": self.resources()})),
            "resources/read" => self.read_resource(p["uri"].as_str().unwrap_or("")).map_err(|e| (-32002, e)),
            _ if id.is_none() => return None,
            _ => Err((-32601, format!("method not found: {method}"))),
        };
        let id = id?;
        Some(match res {
            Ok(r) => json!({"jsonrpc": "2.0", "id": id, "result": r}),
            Err((c, e)) => json!({"jsonrpc": "2.0", "id": id, "error": {"code": c, "message": e}}),
        })
    }
}

fn abs(p: &str) -> String {
    let pb = std::path::Path::new(p);
    let full = if pb.is_absolute() { pb.to_path_buf() } else { std::env::current_dir().map(|d| d.join(pb)).unwrap_or(pb.to_path_buf()) };
    full.to_string_lossy().into_owned()
}

pub fn run() {
    let mut s = Server { runs: BTreeMap::new(), next: 0 };
    let stdin = std::io::stdin();
    let mut out = std::io::stdout().lock();
    for line in stdin.lock().lines() {
        let Ok(line) = line else { break };
        if line.trim().is_empty() {
            continue;
        }
        let reply = match serde_json::from_str::<Value>(&line) {
            Ok(Value::Array(batch)) => {
                let r: Vec<Value> = batch.iter().filter_map(|m| s.handle(m)).collect();
                if r.is_empty() { None } else { Some(json!(r)) }
            }
            Ok(m) => s.handle(&m),
            Err(e) => Some(json!({"jsonrpc": "2.0", "id": null, "error": {"code": -32700, "message": format!("parse error: {e}")}})),
        };
        if let Some(r) = reply {
            let _ = writeln!(out, "{r}");
            let _ = out.flush();
        }
    }
    // runs started here end with the server
    for r in s.runs.values_mut() {
        if matches!(r.child.try_wait(), Ok(None)) {
            let _ = r.child.kill();
        }
    }
}

#[cfg(test)]
pub fn tool_names() -> Vec<String> {
    tools().as_array().map(|a| a.iter().filter_map(|t| t["name"].as_str().map(|s| s.to_string())).collect()).unwrap_or_default()
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_tool_has_a_manual_section() {
        let doc = include_str!("../docs/manual/mcp.md");
        for t in super::tool_names() {
            assert!(doc.contains(&format!("## {t}")), "tool {t} missing in docs/manual/mcp.md");
        }
    }
}
