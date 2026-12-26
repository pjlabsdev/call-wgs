//! Settings: every method switch is an environment variable CALLWGS_X. A variable that is not set
//! takes the value below, which is the measured state (CHANGELOG: numbers of each switch).
//! CALLWGS_DEFAULTS=0 starts from the bare method of brca12-wgs 2.0 instead.

pub const DEFAULTS: &[(&str, &str)] = &[
    ("CALLWGS_TRIM", "40"),
    ("CALLWGS_MATE_CAP", "22"),
    ("CALLWGS_GT_CAP", "1.5"),
    ("CALLWGS_SUPP", "0"),
    ("CALLWGS_FAST", "1"),
    ("CALLWGS_MQ_CAP", "1"),
    ("CALLWGS_ASM_SKIP", "1"),
    ("CALLWGS_CLUSTER_SPAN", "300"),
    ("CALLWGS_PER_START", "50"),
    ("CALLWGS_SPLIT_12", "1"),
    ("CALLWGS_HP_STUTTER", "1"),
    ("CALLWGS_TRACT_JOIN", "1"),
    ("CALLWGS_TRIM_DUP", "1"),
    ("CALLWGS_ASM_KMORE", "1"),
    ("CALLWGS_CAND_AF", "0.1"),
    ("CALLWGS_STRAND2_OFF", "1"),
    ("CALLWGS_HMM8", "1"),
    ("CALLWGS_BAND", "16"),
    ("CALLWGS_MAX_DEPTH", "100"),
    ("CALLWGS_MODEL", "3"),
    ("CALLWGS_GT_MODEL", "3"),
    ("CALLWGS_MIN_MAPQ", "5"),
    ("CALLWGS_KEEP12", "1"),
    ("CALLWGS_SW_BAND", "32"),
    ("CALLWGS_GCIO_BAM", "1"),
    ("CALLWGS_READ_RETRY", "5"),
    ("CALLWGS_CONFLICT_SEQ", "3"),
    ("CALLWGS_CLIP_TRIGGER", "3"),
    ("CALLWGS_DEDUP", "1"),
    ("CALLWGS_PRIOR12_SUP", "3"),
    ("CALLWGS_FLIP_MARGIN", "10"),
    ("CALLWGS_CLIP_NEAR", "5"),
    ("CALLWGS_DOWNSAMPLE", "200"),
    ("CALLWGS_DEPTH_MODEL", "1"),
    ("CALLWGS_SV_SURE", "0.965"),
    ("CALLWGS_SV_SHARE_P", "0.005"),
    ("CALLWGS_SV_BOTH", "1"),
    ("CALLWGS_CNV_SURE", "150"),
    ("CALLWGS_SHARE_P", "0.005"),
    ("CALLWGS_SHARE_REF_P", "0.001"),
    ("CALLWGS_SURE_GQ", "20"),
    ("CALLWGS_HIGH_DEPTH", "4"),
    ("CALLWGS_FEW_P", "0.0005"),
    ("CALLWGS_COPIES", "1"),
    ("CALLWGS_OTHER_LEN", "0.2"),
    ("CALLWGS_NEAR", "10"),
    ("CALLWGS_MISFIT", "0.25"),
    ("CALLWGS_SURE", "0.995"),
    ("CALLWGS_STRAND_ML", "2"),
    ("CALLWGS_CL_REST", "20"),
    ("CALLWGS_SPLIT_PARTS", "1"),
    ("CALLWGS_SAME_SEQ", "1"),
    ("CALLWGS_CONFLICT_SNV", "1"),
    ("CALLWGS_STRAND_KEEP", "1"),
    ("CALLWGS_LOW_DEPTH", "10"),
    ("CALLWGS_SV_MIN", "0.6"),
    ("CALLWGS_SV_WIDE", "1"),
    ("CALLWGS_SV_CROWD", "12"),
    ("CALLWGS_SV_WHOLE", "1"),
    ("CALLWGS_SV_SPAN", "1"),
    ("CALLWGS_SV_SPLIT", "1"),
    ("CALLWGS_CNV_SWITCH", "20"),
    ("CALLWGS_CNV_MIN_LEN", "2000"),
    ("CALLWGS_CNV_UNCLEAR", "0.05"),
    ("CALLWGS_CNV_REPEAT_QUAL", "600"),
    ("CALLWGS_CNV_JOIN", "1"),
    ("CALLWGS_CNV_EMPTY", "1000000"),
];

/// value of a switch: the environment first, then the measured default
pub fn var(name: &str) -> Result<String, std::env::VarError> {
    match std::env::var(name) {
        Err(std::env::VarError::NotPresent) if !std::env::var("CALLWGS_DEFAULTS").is_ok_and(|v| v == "0") => {
            DEFAULTS.iter().find(|d| d.0 == name).map(|d| d.1.to_string()).ok_or(std::env::VarError::NotPresent)
        }
        r => r,
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_default_is_read_somewhere() {
        let src = [include_str!("caller.rs"), include_str!("main.rs"), include_str!("reads.rs"), include_str!("assemble.rs"), include_str!("sv.rs"), include_str!("cnv.rs")].concat();
        for (k, _) in super::DEFAULTS {
            assert!(src.contains(&format!("cfg::var(\"{k}\")")), "{k}");
        }
    }
}
