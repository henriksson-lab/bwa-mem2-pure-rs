# bwa-mem2-pure-rs

A faithful Rust translation of `bwa-mem2`

* 2026-12-29: Version 0.3.0, hardened after 15 rounds of audits:
  * Errors are returned instead of ending the process, and damaged input is reported
  * The binary picks the vector instructions of the CPU at run time
  * Upstream bugs are no longer reproduced, see [DEVIATIONS.md](DEVIATIONS.md). This changes a few records, mostly rescued mates at the ends of contigs, and pairs on references with an `.alt` file such as hg38
  * The API has changed: only `mem_api`, `output` and the error type are public
  * The tests also run on Windows, macOS and ARM
* 2026-09-25: Optimization of load time; now faster than original
* 2026-08-01: Further unix-isms removed. CI added
* 2026-07-02: Safer API for programs integrating bwa-mem2 algorithm, and bug fix to unsafe memory handling. Benchmark updated
* 2026-07-01: Large improvements in paired-end RSS. The shipped CLI now constrains glibc allocator arenas before startup, and the translated seed storage follows upstream's arena-backed layout more closely
* 2026-05-31: new audit; many edge cases now handled better
* 2026-05-15: the `bwa-mem2-rs` binary can be built with mimalloc for about 10% better wall time
* 2026-04-30: Index generation now as fast as original
* 2026-04-26: Passing all tests so far, speed on par with original. More testing needed though - use on your own risk!

Anyone interested in BWA-MEM2 might also be interested in [BWA-MEM3](https://github.com/fg-labs/bwa-mem3). BWA-MEM3 adds features and has correctness fixes but is in C++; while our BWA-MEM2-RS crate aims to replicate the original BWA-MEM2 C++ codebase behavior faithfully, but in Rust.

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## Building the Binary

A release build is required — the workload is CPU-bound and a debug build is roughly an order of magnitude slower.

```sh
cargo build --features cli --release --bin bwa-mem2-rs
```

The binary is written to `target/release/bwa-mem2-rs` and mirrors the upstream subcommands:

```sh
./target/release/bwa-mem2-rs index [-p prefix] <ref.fa>
./target/release/bwa-mem2-rs mem -t <threads> -o out.sam <prefix> <r1.fq> [r2.fq]
```

One binary works on every x86-64 CPU: the fastest instructions (up to AVX-512) are chosen at run
time, and all of them give the same output. There is no need for `target-cpu=native`.

For valid input the output is that of upstream, except where upstream has bugs.
[DEVIATIONS.md](DEVIATIONS.md) lists all differences.

### Input Pipes and Remote Inputs

This Rust port intentionally differs from upstream `bwa-mem2` for command-style
inputs. Upstream accepts filenames beginning with `<` and runs the rest through
the system shell, for example `'< gzip -dc reads.fq.gz'`. This port does not
support that form, because it depends on Unix shell behavior and is awkward to
support correctly on Windows.

Use a normal shell pipeline into stdin instead:

```sh
gzip -dc reads.fq.gz | ./target/release/bwa-mem2-rs mem -t 4 -o out.sam ref -
```

The `-` input still means stdin, matching upstream behavior. Local `.gz` FASTQ
and FASTA inputs are detected and decompressed directly. Remote `http://` and
`https://` inputs are downloaded with Rust code rather than external `curl` or
`wget`. A server that stops sending without closing the connection makes the run
wait. `ftp://` inputs are not supported. The program always has this support.
Library users turn it on with the feature `remote`, which needs a C compiler.

The optional `mimalloc` feature can improve sustained alignment throughput, but
the system allocator starts substantially faster for multi-gigabase references
because the FM-index and `.0123` reference are read directly into very large
allocations. Enable mimalloc when steady-state throughput matters more than
one-process startup time. For profiling builds that keep release optimizations
plus debug symbols, use the `profiling` profile: `cargo build --profile
profiling --features cli --bin bwa-mem2-rs` (output at `target/profiling/bwa-mem2-rs`).

## Library Usage

This checkout changes the 0.3 API. Replace `MemReadPair` with `PairedRead`,
`align_pairs*` with `align_paired*`, and `write_sam_for_pairs` with `write_sam_paired`.
To use this API from a neighboring project, point Cargo at your checkout.

```toml
[dependencies]
bwa-mem2-pure-rs = { path = "../bwa-mem2-rs" }
```

Use `MemAligner::from_fasta` with a buffered FASTA source to build the reference
index in memory. Apply `set_intra_contig_preset` for the CLI's `-x intractg`
scoring and use `batch_bases` to match its default paired-end batch size.

The same `MemAligner` can alternate between single-end and paired-end batches.
The method selects the mode. Use a one-element slice for one read.

| Input or operation | Single-end | Paired-end |
| --- | --- | --- |
| Input element | `SingleRead` | `PairedRead` |
| SAM strings | `align_single` | `align_paired` |
| Structured records | `align_single_records` | `align_paired_records` |
| SAM callback | `align_single_into` | `align_paired_into` |
| Indexed callback | `align_single_into_indexed` | `align_paired_into_indexed` |
| SAM with header | `write_sam_single` | `write_sam_paired` |

Each result or callback corresponds to one read in input order. Both mates
share the same zero-based pair index in the indexed callback.

Use the structured methods to consume core alignment fields without generating
SAM text. Each result owns its read and hits. `write_read` decodes the aligned
bases and numeric quality scores into reusable buffers. Use the SAM methods
when you need auxiliary tags.

Load an existing `bwa-mem2` index once, then align a single read and a pair.

```rust
use std::path::Path;

use bwa_mem2_pure_rs::mem_api::{MemAligner, PairedRead, SingleRead};
use bwa_mem2_pure_rs::output::SharedWriterOutput;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let index_prefix = Path::new("ref/ecoli_rel606");
    let mut aligner = MemAligner::builder(index_prefix)
        .threads(2)
        .build()?;

    let pairs = vec![PairedRead {
        name: "read-1",
        r1: b"ACGTACGTACGT",
        q1: b"FFFFFFFFFFFF",
        r2: b"TGCATGCATGCA",
        q2: b"FFFFFFFFFFFF",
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
    for sam_record in aligner.align_paired(&pairs)? {
        print!("{sam_record}");
    }

    // Or capture output instead of writing to process stdout/stderr.
    let captured = SharedWriterOutput::with_stream_labels(Vec::new());
    aligner.write_sam_paired(&pairs, &captured)?;
    let captured_text = String::from_utf8(captured.into_inner().unwrap()).unwrap();
    assert!(captured_text.contains("[stdout] @SQ"));

    Ok(())
}
```

The repository also includes a compile-checked example:

```sh
cargo run --example mem_api -- ref/ecoli_rel606
```

The index files must already exist for `index_prefix`, for example from `mem_api::build_index` or `bwa-mem2-rs index -p ref/ecoli_rel606 ref/ecoli_rel606.fasta`. For server applications that already use Rayon, pass an existing `Arc<rayon::ThreadPool>` with `.thread_pool(pool)` to share it instead of creating an internal pool. Unless `.threads(n)` is given, all of its threads are used. The insert size is estimated from the pairs of each call, which needs at least ten good pairs; use `set_insert_size` for smaller batches. The `output` module also provides `StdioOutput` and `SharedWriterOutput` for stdout/stderr-style library capture.

Library consumers do not get [`mimalloc`](https://docs.rs/mimalloc/latest/mimalloc/) through default features. Register mimalloc, or another high-performance allocator such as `jemallocator`, when sustained alignment throughput matters more than startup. The default glibc allocator scales poorly under the per-thread allocation pressure of `mem`; on the 700k-read E. coli fixture, mimalloc reduces wall time by roughly 11% at `-t 1` and 17% at `-t 4`. Conversely, glibc is substantially faster when bulk-loading a multi-gigabyte FM-index, so short-lived commands over very large references should retain the default allocator.

Errors are typed (`bwa_mem2_pure_rs::Error`). Reads, options and index files are checked, and problems
are returned instead of printed. `mem_api::build_index` writes index files.

## Benchmark Setup

Original benchmark baseline: vendored upstream BWA-MEM2 from
`https://github.com/bwa-mem2/bwa-mem2`, commit `97978f950c3a`
(`v2.3-1-g97978f9`).

### Version 0.3.0, 2026-12-29

CPU time (user and system) and peak memory, as medians of 3 to 7 runs that alternate between Rust and
`bwa-mem2.avx512bw`, on an Intel Xeon Gold 6138. Other jobs were running on the machine, and runs of
the same program differ by 10 to 20%, so small differences mean nothing. The output is identical in
all cases.

| Benchmark | Rust CPU | C++ CPU | Rust memory | C++ memory |
|---|---:|---:|---:|---:|
| `tutorial_bwa_small`, `-t 1` | 25.6 s | 26.5 s | 232 MB | 239 MB |
| `tutorial_bwa_small`, `-t 4` | 22.1 s | 25.4 s | 236 MB | 246 MB |
| `ecoli_miseq_2x250`, `-t 1` | 2.7 s | 2.6 s | 44 MB | 46 MB |
| `ecoli_miseq_2x250`, `-t 1 -k 5` | 42.6 s | 43.6 s | 354 MB | 547 MB |
| `index` of E. coli | 3.1 s | 3.1 s | 108 MB | 110 MB |

`scripts/benchmark-median-real-data.sh` measures the elapsed time on an idle machine.

### Historical Index Benchmark

The historical README index-construction benchmark used the first approximately
50 MB of HOVD FASTA records from
`/husky/henriksson/atrandi/kraken_ref/hovd/rep2/HOVD-geneseqences.fasta`,
written to `.tmp/index_bench_hovd50/hovd_first_records_50mb.fa`. That source
file is no longer available, so these numbers are from an older version.

| Command | Wall time | Max RSS |
|---|---:|---:|
| `bwa-mem2-rs index` | 33.90s | 1,215,016 KB |
| upstream `bwa-mem2.avx512bw index` | 33.09s | 1,278,304 KB |
| Rust/C++ ratio | 1.02x | 0.95x |

The generated `.amb`, `.ann`, `.pac`, `.0123`, and `.bwt.2bit.64` files were
md5-identical between Rust and upstream C++ for that historical fixture.

## License

MIT (derived from original code)

## Citation

Vasimuddin Md, Sanchit Misra, Heng Li, Srinivas Aluru. Efficient Architecture-Aware Acceleration of BWA-MEM for Multicore Systems. IEEE Parallel and Distributed Processing Symposium (IPDPS), 2019. <https://doi.org/10.1109/IPDPS.2019.00041>

If you use our translation, we recommend that you also cite the precise version you use. If you link to [crates.io](http://crates.io), you can cite the version number;
but if you link to our Git repository, for reproducibility, it is better that you provide the URL to the repository and the git hash (Github lists it high up on the page as 7 letters, under the Code button, e.g. '21751cd')

In addition, we appreciate if you cite the paper below describing the translation approach. If for some reason you struggle with journal citation limits, please prioritizing citing the original software over our translation paper.

> Johan Henriksson. Static analysis-guided agentic AI translation enables Rust as a full stack bioinformatics language. arXiv:2608.13029, 2026. https://doi.org/10.48550/arXiv.2608.13029
