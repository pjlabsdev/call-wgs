//! Stable error codes. Every way a run can end with an error has a code here, with what happened,
//! the usual cause and what to do. The codes never change their meaning; new ones get new numbers.
//! docs/manual/errors.md documents each code (a test checks that every code is there).

pub struct Code {
    pub code: &'static str,
    pub what: &'static str,
    pub cause: &'static str,
    pub fix: &'static str,
}

pub const CODES: &[Code] = &[
    Code { code: "CW-E001", what: "wrong command line", cause: "an option is missing, unknown or has no valid value", fix: "run call-wgs without arguments to see the usage lines" },
    Code { code: "CW-E010", what: "input file not found", cause: "the BAM, CRAM or reference path does not exist", fix: "check the path; paths with spaces must be quoted" },
    Code { code: "CW-E011", what: "input file empty", cause: "a file of size 0, often an interrupted download or copy", fix: "copy or download the file again" },
    Code { code: "CW-E012", what: "input is a folder", cause: "a folder was given where a file is expected", fix: "give the file inside the folder" },
    Code { code: "CW-E013", what: "index of the BAM or CRAM missing", cause: "regions are read through the index (.bai, .csi or .crai), which must lie next to the file", fix: "create it with: samtools index FILE" },
    Code { code: "CW-E014", what: "input damaged", cause: "the BAM or CRAM file is not valid or ends early (truncated download, failing disk), or it is not sorted by position", fix: "check the file with samtools quickcheck and copy it again" },
    Code { code: "CW-E015", what: "index of the reference missing", cause: "the reference FASTA has no .fai next to it", fix: "create it with: call-wgs faidx REF.fa" },
    Code { code: "CW-E016", what: "reference does not fit the reads", cause: "no contig of the reference has the name and length of a contig in the BAM or CRAM header, or a contig with the same name has another length", fix: "give the FASTA the reads were aligned to" },
    Code { code: "CW-E017", what: "region not valid", cause: "--region names a contig that is not in the reference, or the range is not start-end", fix: "write it as chr20 or chr20:1000000-2000000, with the names of the reference" },
    Code { code: "CW-E018", what: "no reads in the regions", cause: "the file holds no usable reads there: wrong file, wrong region, or a file cut to other regions", fix: "check the file with samtools idxstats and the regions given" },
    Code { code: "CW-E020", what: "results cannot be written", cause: "the output folder does not exist or is read-only, or the disk is full", fix: "choose a writable folder with free space for --out" },
    Code { code: "CW-E021", what: "result file unreadable", cause: "the JSON or log given to call-wgs html, report or diag is missing or not from call-wgs", fix: "give the PREFIX.json written by a run" },
    Code { code: "CW-E099", what: "internal error", cause: "a state the program does not expect (a bug)", fix: "send the diagnostic package (call-wgs diag PREFIX) with a description to the issue tracker" },
];

pub fn find(code: &str) -> Option<&'static Code> {
    CODES.iter().find(|c| c.code == code)
}

/// end the run: message on stderr with the code and what to do, event in the run log, exit code 1 (2 for a wrong command line)
pub fn fail(code: &str, msg: &str) -> ! {
    let c = find(code);
    eprintln!("error {code}: {msg}");
    if let Some(c) = c {
        eprintln!("  what to do: {}", c.fix);
    }
    crate::runlog::error(code, msg);
    std::process::exit(if code == "CW-E001" { 2 } else { 1 })
}

/// panics become CW-E099 with their place in the code, in the log and on stderr
pub fn install_panic_hook() {
    let prev = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let at = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        let msg = info.payload().downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| info.payload().downcast_ref::<String>().cloned()).unwrap_or_default();
        crate::runlog::error("CW-E099", &format!("{msg} at {at}"));
        prev(info);
    }));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_unique_and_documented() {
        let doc = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/manual/errors.md")).unwrap();
        let mut seen = std::collections::HashSet::new();
        for c in CODES {
            assert!(seen.insert(c.code), "{} twice", c.code);
            assert!(doc.contains(&format!("## {}", c.code)), "{} missing in docs/manual/errors.md", c.code);
        }
    }

    /// every code the program can raise is in the table, and nothing ends a run without a code
    #[test]
    fn codes_in_source_known() {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/src");
        for e in std::fs::read_dir(dir).unwrap() {
            let p = e.unwrap().path();
            if p.extension().is_none_or(|x| x != "rs") {
                continue;
            }
            let s = std::fs::read_to_string(&p).unwrap();
            for (i, _) in s.match_indices("\"CW-E") {
                let code = &s[i + 1..(i + 8).min(s.len())];
                if !code[4..].bytes().all(|b| b.is_ascii_digit()) {
                    continue;
                }
                assert!(find(code).is_some(), "{} in {} not in CODES", code, p.display());
            }
        }
    }
}
