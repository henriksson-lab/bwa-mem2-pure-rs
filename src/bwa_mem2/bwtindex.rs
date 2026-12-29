#![allow(
    dead_code,
    non_snake_case,
    non_camel_case_types,
    non_upper_case_globals
)]

//! Port of `bwa-mem2/src/bwtindex.cpp`.

use crate::bwa_mem2::bntseq::bns_fasta2bntseq;
use crate::bwa_mem2::fmi_search::FMI_search;
use crate::error::{Error, Result};
use std::time::Instant;

// --- bwtindex.cpp ---

const USAGE: &str = "Usage: bwa-mem2 index [-p prefix] <in.fasta>";

/// The "index" subcommand entry point (parses `-p prefix` then calls
/// `bwa_idx_build`). Mirrors `bwa_index` in `bwa-mem2/src/bwtindex.cpp`.
#[doc = "Original function: bwa_index:43"]
pub fn bwa_index(argv: &[String]) -> i32 {
    let mut prefix: Option<String> = None;
    let mut fa: Option<String> = None;
    let mut i = 1;
    let mut end_options = false;
    while i < argv.len() {
        if !end_options && argv[i] == "--" {
            end_options = true;
        } else if !end_options && argv[i].starts_with("-p") && argv[i] != "-p" {
            prefix = Some(argv[i][2..].to_string());
        } else if !end_options && argv[i] == "-p" {
            i += 1;
            if i >= argv.len() {
                eprintln!("[E::bwa_index] option '-p' needs a value\n{USAGE}");
                return 1;
            }
            prefix = Some(argv[i].clone());
        } else if !end_options && argv[i].starts_with('-') && argv[i] != "-" {
            eprintln!("[E::bwa_index] unknown option '{}'\n{USAGE}", argv[i]);
            return 1;
        } else if fa.is_none() {
            fa = Some(argv[i].clone());
        } else {
            // Upstream only requires at least one FASTA operand; extra positional
            // arguments are left unused after getopt has found options.
        }
        i += 1;
    }

    let Some(fa) = fa else {
        eprintln!("{USAGE}");
        return 1;
    };

    let prefix = prefix.unwrap_or_else(|| fa.clone());
    let t = Instant::now();
    match bwa_idx_build(&fa, &prefix) {
        Ok(()) => {
            eprintln!("[bwa_index] {:.2} sec", t.elapsed().as_secs_f32());
            0
        }
        Err(err) => {
            eprintln!("[E::bwa_index] {err}");
            1
        }
    }
}

/// The files of an index, by what follows the prefix.
pub(crate) const INDEX_SUFFIXES: [&str; 5] = ["0123", "amb", "ann", "bwt.2bit.64", "pac"];

/// Pack the FASTA at `fa` into the `<prefix>.pac`/`.ann`/`.amb` triplet and
/// then build the FM-index over it (writing `<prefix>.bwt.2bit.64` and the
/// other index files). Mirrors `bwa_idx_build` in
/// `bwa-mem2/src/bwtindex.cpp`.
///
/// # Arguments
/// * `fa` - path to the input FASTA (gzip auto-detected by stream magic).
/// * `prefix` - output index prefix.
#[doc = "Original function: bwa_idx_build:61"]
pub fn bwa_idx_build(fa: &str, prefix: &str) -> Result<()> {
    // Nucleotide indexing: pack the FASTA into a .pac/.ann/.amb triplet, then
    // build the FM-index over it.
    for suffix in INDEX_SUFFIXES {
        crate::input::check_output(&format!("{prefix}.{suffix}"), &[fa])?;
    }
    let reader = crate::input::open(fa)?;
    // Unless it ends normally, this must not leave files of an older index next to the new ones.
    // They are emptied, since the directory may not be writable, or they may be links.
    for suffix in ["0123", "bwt.2bit.64"] {
        let path = format!("{prefix}.{suffix}");
        let file = std::fs::OpenOptions::new().write(true).open(&path);
        match file.and_then(|file| file.set_len(0)) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                return Err(Error::io(format!("failed to replace '{path}'"), e));
            }
            _ => {}
        }
    }
    bns_fasta2bntseq(reader, prefix, 1).map_err(|e| match e {
        Error::InvalidReference(what) => Error::InvalidReference(format!("{what}, in `{fa}`")),
        Error::Io { context, source } => {
            // The packing does not know what it reads.
            Error::io(context.replace("`reference`", &format!("`{fa}`")), source)
        }
        e => e,
    })?;
    FMI_search::ctor(prefix).build_index()
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::io::Write;
    use std::time::{SystemTime, UNIX_EPOCH};

    use super::{bwa_idx_build, bwa_index};
    use flate2::write::GzEncoder;
    use flate2::Compression;

    fn temp_dir() -> std::path::PathBuf {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        // The clock can be too coarse to tell tests apart that run at the same time.
        let thread = std::thread::current().id();
        dir.push(format!("bwa_mem2_rs_bwtindex_{nanos}_{thread:?}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        dir
    }

    /// Upstream empties the input in some of these cases.
    #[test]
    fn the_reference_is_not_overwritten() {
        let dir = temp_dir();
        let prefix = dir.join("y").to_str().unwrap().to_string();
        for suffix in super::INDEX_SUFFIXES {
            let fasta = format!("{prefix}.{suffix}");
            fs::write(&fasta, b">a\nACGT\n").unwrap();
            assert!(bwa_idx_build(&fasta, &prefix).is_err(), "{suffix}");
            assert_eq!(fs::read(&fasta).unwrap(), b">a\nACGT\n");
            fs::remove_file(&fasta).unwrap();
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn bwa_idx_build_writes_pack_and_marker_files() {
        let dir = temp_dir();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("idx");
        fs::write(&fasta, b">chr1\nACGT\n").expect("write fasta");

        bwa_idx_build(
            fasta.to_str().expect("utf8"),
            prefix.to_str().expect("utf8"),
        )
        .unwrap();
        assert!(std::path::Path::new(&format!("{}.pac", prefix.display())).is_file());
        assert!(std::path::Path::new(&format!("{}.bwt.2bit.64", prefix.display())).is_file());
        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn failed_build_leaves_no_older_index() {
        let dir = temp_dir();
        let fasta = dir.join("ref.fa");
        let (fasta, prefix) = (fasta.to_str().unwrap(), dir.join("idx"));
        let prefix = prefix.to_str().unwrap();
        fs::write(fasta, b">chr1\nACGTTGCA\n").unwrap();
        bwa_idx_build(fasta, prefix).unwrap();
        bwa_idx_build(fasta, prefix).unwrap();
        fs::write(fasta, b"").unwrap();
        assert!(bwa_idx_build(fasta, prefix).is_err());
        for suffix in ["0123", "bwt.2bit.64"] {
            let len = fs::metadata(format!("{prefix}.{suffix}")).unwrap().len();
            assert_eq!(len, 0, "{suffix}");
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn bwa_idx_build_detects_gzip_without_suffix() {
        let dir = temp_dir();
        let fasta = dir.join("ref-compressed");
        let prefix = dir.join("idx_gz_magic");
        let mut gz = GzEncoder::new(Vec::new(), Compression::default());
        gz.write_all(b">chr1\nACGT\n").expect("write gz");
        fs::write(&fasta, gz.finish().expect("finish gz")).expect("write fasta");

        bwa_idx_build(
            fasta.to_str().expect("utf8"),
            prefix.to_str().expect("utf8"),
        )
        .unwrap();
        assert!(std::path::Path::new(&format!("{}.pac", prefix.display())).is_file());
        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn bwa_index_parses_prefix_flag() {
        let dir = temp_dir();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("pref");
        fs::write(&fasta, b">chr1\nACGT\n").expect("write fasta");
        let argv = vec![
            "bwa-mem2".to_string(),
            "-p".to_string(),
            prefix.to_str().expect("utf8").to_string(),
            fasta.to_str().expect("utf8").to_string(),
        ];
        assert_eq!(bwa_index(&argv), 0);
        assert!(std::path::Path::new(&format!("{}.pac", prefix.display())).is_file());
        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn bwa_index_accepts_prefix_after_fasta_like_getopt_permutation() {
        let dir = temp_dir();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("pref_late");
        fs::write(&fasta, b">chr1\nACGT\n").expect("write fasta");
        let argv = vec![
            "bwa-mem2".to_string(),
            fasta.to_str().expect("utf8").to_string(),
            "-p".to_string(),
            prefix.to_str().expect("utf8").to_string(),
        ];
        assert_eq!(bwa_index(&argv), 0);
        assert!(std::path::Path::new(&format!("{}.pac", prefix.display())).is_file());
        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn bwa_index_honors_getopt_option_terminator() {
        let dir = temp_dir();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("pref_dashdash");
        fs::write(&fasta, b">chr1\nACGT\n").expect("write fasta");
        let argv = vec![
            "bwa-mem2".to_string(),
            "-p".to_string(),
            prefix.to_str().expect("utf8").to_string(),
            "--".to_string(),
            fasta.to_str().expect("utf8").to_string(),
        ];
        assert_eq!(bwa_index(&argv), 0);
        assert!(std::path::Path::new(&format!("{}.pac", prefix.display())).is_file());
        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn bwa_index_accepts_attached_prefix_value_like_getopt() {
        let dir = temp_dir();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("pref_attached");
        fs::write(&fasta, b">chr1\nACGT\n").expect("write fasta");
        let argv = vec![
            "bwa-mem2".to_string(),
            format!("-p{}", prefix.to_str().expect("utf8")),
            fasta.to_str().expect("utf8").to_string(),
        ];
        assert_eq!(bwa_index(&argv), 0);
        assert!(std::path::Path::new(&format!("{}.pac", prefix.display())).is_file());
        fs::remove_dir_all(&dir).expect("cleanup");
    }
}
