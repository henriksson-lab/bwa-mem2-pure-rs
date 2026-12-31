use std::env;
use std::path::PathBuf;

use bwa_mem2_pure_rs::mem_api::{MemAligner, PairedRead, SingleRead};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let index_prefix = env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .ok_or("usage: cargo run --example mem_api -- <index-prefix>")?;

    let mut aligner = MemAligner::builder(&index_prefix).threads(2).build()?;

    let pairs = [PairedRead {
        name: "example-read-1",
        r1: b"ACGTACGTACGTACGTACGTACGTACGTACGT",
        q1: b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
        r2: b"TGCATGCATGCATGCATGCATGCATGCATGCA",
        q2: b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
    }];

    let read = SingleRead {
        name: "unpaired",
        seq: b"ACGTACGTACGTACGTACGTACGTACGTACGT",
        qual: b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
    };
    print!("{}", aligner.sam_header()?);
    for sam in aligner.align_single(&[read])? {
        print!("{sam}");
    }
    aligner.align_paired_into_indexed(&pairs, |pair_index, sam_record| {
        let _input_pair = &pairs[pair_index];
        print!("{sam_record}");
        Ok(())
    })?;

    Ok(())
}
